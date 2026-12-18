# BVH: the numerically stable Benders subproblem decomposition of Byeon and Van
# Hentenryck (2019, arXiv:1902.04375) for bilevel problems with LP followers.
#
# For a binary leader decision x̂ (in the leader variables of the linking rows),
# the separation of a BVH subsolver works in two steps (Algorithm 2 of the paper):
#
#   1. Solve every member follower k for x̂ and obtain its optimal value O_k. If
#      a follower is infeasible, add a feasibility cut from its Farkas ray.
#   2. Solve the response model min Σ r_k s.t. y feasible, coupling rows,
#      c_k(y_k) <= O_k. Its duals give the cut
#
#         t >= D(x̂) - Σ_rows π_i a_i (x - x̂) - Σ_k w_k (M_k - O_k) g_k(x),
#
#      where D(x̂) is the dual objective at x̂, w_k = -π(c_k <= O_k) >= 0, M_k an
#      upper bound on c_k and g_k the no-good function of x̂ over the binary
#      leader variables of follower k. If the response model is infeasible, its
#      Farkas ray gives the same expression with left-hand side 0.
#
# The cut is valid: at any leader decision x', the duals are dual feasible for
# the response model at x'. Where x' agrees with x̂ on the linking variables of
# follower k, O'_k = O_k; otherwise g_k(x') >= 1 and O'_k <= M_k.

using Base.Threads

const BVH_SEPARATION_GRACE = 2.0  # seconds the separation of a candidate may run past the time limit
const BVH_VALUE_TOL = 1e-7     # relative slack of the value rows c_k(y) <= O_k (avoids false infeasibility)
const BVH_VIOLATION_TOL = 1e-6  # relative tolerance of the violation test of optimality cuts

"""A cut `lhs_t * t >= constant + Σ coeffs[x] x` of a BVH subsolver (`lhs_t` is 1 or 0)."""
struct BVHCut
    sub::String
    feasibility::Bool
    constant::Float64
    coeffs::Dict{VariableRef,Float64}
    value_at_xhat::Float64  # right-hand side at the separated leader decision
end

############ Right-hand sides and duals ############

_bvh_rhs(row::BVHRow, xhat) = row.rhs0 - sum((a * xhat[x] for (x, a) in row.x_terms); init=0.0)

function _bvh_set_rhs!(rows::Vector{BVHRow}, xhat)
    for row in rows
        set_normalized_rhs(row.con, _bvh_rhs(row, xhat))
    end
end

"""
Dual objective `Σ π_i b_i` of an LP at the current right-hand sides, with the
duals of the last solve (an optimal dual solution or a Farkas ray). Variable
bounds are included. For a ray, `with_objective_constant = false`.
"""
function _bvh_dual_objective(model::JuMP.Model; with_objective_constant::Bool=true)
    value = with_objective_constant ? Float64(JuMP.constant(objective_function(model))) : 0.0
    for (F, S) in list_of_constraint_types(model)
        (F == AffExpr || F == VariableRef) || continue
        for con in all_constraints(model, F, S)
            d = dual(con)
            iszero(d) && continue
            set = constraint_object(con).set
            constant = F == AffExpr ? Float64(JuMP.constant(constraint_object(con).func)) : 0.0
            if set isa MOI.LessThan
                value += d * (set.upper - constant)
            elseif set isa MOI.GreaterThan
                value += d * (set.lower - constant)
            elseif set isa MOI.EqualTo
                value += d * (set.value - constant)
            elseif set isa MOI.Interval
                value += d * ((d > 0 ? set.lower : set.upper) - constant)
            end
        end
    end
    return value
end

"""Add the leader terms of the rows to a cut: Σ π_i (b_i(x) - b_i(x̂)) = Σ -π_i a_i (x - x̂)."""
function _bvh_add_row_terms!(coeffs, constant::Base.RefValue{Float64}, rows::Vector{BVHRow}, xhat,
                             duals=(dual(row.con) for row in rows))
    for (row, π) in zip(rows, duals)
        isempty(row.x_terms) && continue
        iszero(π) && continue
        for (x, a) in row.x_terms
            coeffs[x] = get(coeffs, x, 0.0) - π * a
            constant[] += π * a * xhat[x]
        end
    end
end

"""Add `-weight * g(x)`, the no-good term of x̂ over `vars`, to a cut."""
function _bvh_add_nogood!(coeffs, constant::Base.RefValue{Float64}, vars, xhat, weight::Float64)
    weight > 0 || return
    for x in vars
        if xhat[x] > 0.5
            constant[] -= weight          # -weight * (1 - x)
            coeffs[x] = get(coeffs, x, 0.0) + weight
        else
            coeffs[x] = get(coeffs, x, 0.0) - weight   # -weight * x
        end
    end
end

_bvh_cut_value(constant, coeffs, xhat) = constant + sum((c * xhat[x] for (x, c) in coeffs); init=0.0)

function _bvh_cut(sub, feasibility, constant, coeffs, xhat)
    filter!(p -> abs(p.second) > 1e-12, coeffs)
    return BVHCut(name(sub), feasibility, constant, coeffs, _bvh_cut_value(constant, coeffs, xhat))
end

############ Separation ############

function _bvh_time_left(time_limit, start)
    left = time_limit - (time() - start)
    left > 0 || throw(TimeoutException("Time limit reached in the BVH separation."))
    return left
end

function _bvh_optimize!(model, time_left)
    set_time_limit_sec(model, max(time_left, 1e-3))
    optimize!(model)
    status = termination_status(model)
    status == MOI.TIME_LIMIT && throw(TimeoutException("Time limit reached in an LP of the BVH separation."))
    return status
end

_bvh_infeasible(status) = status in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)

function _bvh_has_ray(model)
    return dual_status(model) == MOI.INFEASIBILITY_CERTIFICATE
end

"""Optimal value of follower `member` for x̂, or a feasibility cut if it is infeasible."""
function _bvh_follower_value(sub::SubSolverBVH, member::BVHMember, xhat, time_left)
    if !isnothing(member.oracle)
        # the key type of the resources, as in the query of GBC (mixed keys give a common supertype)
        T = eltype(_narrow(collect(keys(member.resources))))
        query = FollowerQuery{T}(1.0, 0.0,
            Dict{T,Float64}(a => 0.0 for a in keys(member.resources)),
            Dict{T,Bool}(a => xhat[x] > 0.5 for (a, x) in member.resources), time_left)
        response = member.oracle(query)
        response.feasible && return response.follower_objective, nothing
        # No ray: cut off x̂ by the no-good over the follower's linking variables.
        coeffs, constant = Dict{VariableRef,Float64}(), Ref(1.0)
        _bvh_add_nogood!(coeffs, constant, member.nogood, xhat, 1.0)   # 0 >= 1 - g(x)
        return nothing, _bvh_cut(sub, true, constant[], coeffs, xhat)
    end

    _bvh_set_rhs!(member.rows, xhat)
    status = _bvh_optimize!(member.model, time_left)
    status == MOI.OPTIMAL && return objective_value(member.model), nothing
    if _bvh_infeasible(status) && _bvh_has_ray(member.model)
        coeffs, constant = Dict{VariableRef,Float64}(), Ref(_bvh_dual_objective(member.model; with_objective_constant=false))
        _bvh_add_row_terms!(coeffs, constant, member.rows, xhat)
        return nothing, _bvh_cut(sub, true, constant[], coeffs, xhat)
    end
    error("The LP of follower $(member.name) terminated with status $(status) (dual status $(dual_status(member.model))).")
end

"""
The BVH cut of `sub` at x̂ from a dual solution of the response model: the
dual objective `D` at x̂, the duals `πs` of `sub.response_rows` and the weights
`ws` (`w_k = -dual` of the value row of member k).
"""
function _bvh_assemble_cut(sub::SubSolverBVH, feasibility::Bool, D, πs, ws, values, caps, xhat)
    constant = Ref(Float64(D))
    coeffs = Dict{VariableRef,Float64}()
    _bvh_add_row_terms!(coeffs, constant, sub.response_rows, xhat, πs)
    # value at x̂: the row and no-good terms vanish, the value rows count at O_k
    value_at_xhat = Float64(D)
    for (member, w, value, cap) in zip(sub.members, ws, values, caps)
        w > 1e-12 || continue
        feasibility || (value_at_xhat += w * (cap - value))
        if !isnothing(member.dual_value)
            # classical form: the value row -w (c_k - c0) <= -w (cap - c0) becomes -w (λ'b(x) - c0),
            # where λ'b(x) <= O_k(x) is the follower's dual objective in the master
            constant[] += w * cap - w * JuMP.constant(member.dual_value)
            for (v, c) in member.dual_value.terms
                coeffs[v] = get(coeffs, v, 0.0) - w * c
            end
            continue
        end
        # the duals are feasible for every right-hand side: evaluate the value row at O_k, not at the slack cap
        feasibility || (constant[] += w * (cap - value))
        _bvh_add_nogood!(coeffs, constant, member.nogood, xhat, w * max(member.bound - (feasibility ? cap : value), 0.0))
    end
    filter!(p -> abs(p.second) > 1e-12, coeffs)
    return BVHCut(name(sub), feasibility, constant[], coeffs, value_at_xhat)
end

"""
    _bvh_dual_block!(master, fm, rows, bounds, objective, name) -> AffExpr

Add the LP dual of the follower model `fm` (objective `objective`) to the master:
one dual variable `λ_i` per row and variable bound of `fm`, dual feasibility
`Σ_i λ_i a_ij = c_j`, and the dual objective `λ'b(x)`. The linking rows `rows`
have right-hand sides `rhs0 - Σ a x`; their products `λ_i x` are linearized with
McCormick inequalities for `|λ_i| <= bounds[i]` (exact for binary `x`). Returns
the dual objective (with the objective constant) as an expression in master
variables. By weak duality it is at most the follower's optimal value at `x`,
and equal to it if the bounds admit an optimal dual solution.
"""
function _bvh_dual_block!(master::JuMP.Model, fm::JuMP.Model, rows::Vector{BVHRow}, bounds::Vector{Float64},
                          objective::AffExpr, name::String)
    link_index = Dict(row.con => i for (i, row) in enumerate(rows))
    feasibility = Dict{VariableRef,AffExpr}(v => AffExpr(0.0) for v in all_variables(fm))
    dual_value = AffExpr(Float64(JuMP.constant(objective)))
    count = 0
    for (F, S) in list_of_constraint_types(fm)
        (F == AffExpr || F == VariableRef) || error("BVH dual bounds: unsupported constraint type $(F) in follower $(name).")
        sense = S <: MOI.LessThan ? :le : S <: MOI.GreaterThan ? :ge : S <: MOI.EqualTo ? :eq :
                error("BVH dual bounds: unsupported constraint set $(S) in follower $(name).")
        for con in all_constraints(fm, F, S)
            obj = constraint_object(con)
            i = F == AffExpr ? get(link_index, con, 0) : 0
            terms = F == VariableRef ? [(obj.func, 1.0)] : [(v, c) for (v, c) in obj.func.terms]
            rhs0 = i > 0 ? rows[i].rhs0 : F == VariableRef ? MOI.constant(obj.set) : normalized_rhs(con)
            x_terms = i > 0 ? rows[i].x_terms : Tuple{VariableRef,Float64}[]
            count += 1
            λ = @variable(master, base_name = "bvh_dual_$(name)[$(count)]")
            sense == :le && set_upper_bound(λ, 0.0)
            sense == :ge && set_lower_bound(λ, 0.0)
            for (v, c) in terms
                add_to_expression!(feasibility[v], c, λ)
            end
            add_to_expression!(dual_value, rhs0, λ)
            isempty(x_terms) && continue
            M = bounds[i]
            (isfinite(M) && M > 0) || error("BVH dual bounds: follower $(name) needs a positive big-M for linking row $(i), got $(M).")
            L, U = sense == :le ? (-M, 0.0) : sense == :ge ? (0.0, M) : (-M, M)
            set_lower_bound(λ, L)
            set_upper_bound(λ, U)
            for (x, a) in x_terms       # λ (rhs0 - Σ a x): the product z = λ x
                z = @variable(master, lower_bound = L, upper_bound = U, base_name = "bvh_dualx_$(name)[$(count)]")
                @constraint(master, z >= L * x)
                @constraint(master, z <= U * x)
                @constraint(master, z >= λ - U * (1 - x))
                @constraint(master, z <= λ - L * (1 - x))
                add_to_expression!(dual_value, -a, z)
            end
        end
    end
    costs = Dict(v => c for (v, c) in objective.terms)
    for (v, expr) in feasibility
        @constraint(master, expr == get(costs, v, 0.0))
    end
    return dual_value
end

"""
    bvh_separate(sub::SubSolverBVH, xhat, time_limit; pareto = nothing) -> Vector{BVHCut}

The BVH cuts of `sub` at the leader decision `xhat` (master leader variable =>
value, binary in the no-good variables). Returns feasibility cuts if a member
follower or the response model is infeasible, and otherwise one optimality cut
that is exact at `xhat`. With a `BVHParetoContext`, the optimality cut uses the
dual solution that its Pareto model selects (see `_bvh_pareto_duals`).
"""
function bvh_separate(sub::SubSolverBVH, xhat, time_limit; pareto::Union{Nothing,BVHParetoContext}=nothing)
    start = time()
    values = Float64[]
    feasibility_cuts = BVHCut[]
    for member in sub.members
        value, cut = _bvh_follower_value(sub, member, xhat, _bvh_time_left(time_limit, start))
        isnothing(cut) ? push!(values, value) : push!(feasibility_cuts, cut)
    end
    isempty(feasibility_cuts) || return feasibility_cuts

    # step 2: the leader's best response among the followers' optimal responses
    caps = [v + BVH_VALUE_TOL * max(1.0, abs(v)) for v in values]
    for (member, cap) in zip(sub.members, caps)
        # the row holds the linear part of c_k; its constant is on the right-hand side
        set_normalized_rhs(member.value_row, cap - JuMP.constant(member.objective))
    end
    _bvh_set_rhs!(sub.response_rows, xhat)
    status = _bvh_optimize!(sub.response, _bvh_time_left(time_limit, start))

    feasibility = false
    if status == MOI.OPTIMAL
        D = _bvh_dual_objective(sub.response)
    elseif _bvh_infeasible(status) && _bvh_has_ray(sub.response)
        feasibility = true
        D = _bvh_dual_objective(sub.response; with_objective_constant=false)
    else
        error("The response LP of BVH subsolver $(sub.name) terminated with status $(status) (dual status $(dual_status(sub.response))). " *
              "An unbounded response LP means that the leader objective is unbounded over the followers' optimal responses.")
    end
    πs = [dual(row.con) for row in sub.response_rows]
    ws = [-dual(member.value_row) for member in sub.members]   # dual of c_k(y) <= O_k is <= 0
    cut = _bvh_assemble_cut(sub, feasibility, D, πs, ws, values, caps, xhat)
    (feasibility || isnothing(pareto)) && return [cut]

    # Pareto selection among the optimal duals
    t0 = time()
    selected = try
        _bvh_pareto_duals(pareto.models[sub.name], sub, pareto, xhat, values, caps, D, _bvh_time_left(time_limit, start))
    catch err
        err isa TimeoutException && rethrow()
        @debug "Pareto LP of BVH subsolver $(sub.name) failed: $(sprint(showerror, err))"
        nothing
    end
    Threads.atomic_add!(pareto.time, time() - t0)
    if !isnothing(selected)
        pcut = _bvh_assemble_cut(sub, false, selected..., values, caps, xhat)
        # keep it only if it is (numerically) exact at x̂
        if pcut.value_at_xhat >= cut.value_at_xhat - 10 * BVH_PARETO_TOL * max(1.0, abs(cut.value_at_xhat))
            Threads.atomic_add!(pareto.cuts, 1)
            return [pcut]
        end
    end
    Threads.atomic_add!(pareto.failures, 1)
    return [cut]
end

############ Pareto cut selection ############

const BVH_PARETO_TOL = 1e-9  # relative band of the dual objective at x̂ in the Pareto model

"""
    _bvh_pareto_model(sub::SubSolverBVH, factory) -> Union{BVHPareto,Nothing}

Build the Pareto model of `sub` (see `BVHPareto`) from a copy of its response
model: nonzero variable bounds become rows, equality response rows are split,
and the homogenization column `μ` is added. Returns `nothing` (with a warning)
for unsupported rows (interval constraints).
"""
function _bvh_pareto_model(sub::SubSolverBVH, factory)
    copied, refmap = copy_model(sub.response)
    set_optimizer(copied, factory)
    link_index = Dict(refmap[row.con] => j for (j, row) in enumerate(sub.response_rows))
    value_index = Dict(refmap[m.value_row] => k for (k, m) in enumerate(sub.members))

    # variable bounds other than 0 become rows (their right-hand sides are scaled by μ)
    for v in all_variables(copied)
        if is_fixed(v)
            val = fix_value(v)
            iszero(val) && continue
            unfix(v)
            @constraint(copied, 1.0 * v == val)
            continue
        end
        if has_lower_bound(v) && !iszero(lower_bound(v))
            lb = lower_bound(v); delete_lower_bound(v); @constraint(copied, 1.0 * v >= lb)
        end
        if has_upper_bound(v) && !iszero(upper_bound(v))
            ub = upper_bound(v); delete_upper_bound(v); @constraint(copied, 1.0 * v <= ub)
        end
    end

    if !isempty(all_constraints(copied, AffExpr, MOI.Interval{Float64}))
        @warn "BVH subsolver $(sub.name) has interval constraints; its cuts are not Pareto-selected."
        return nothing
    end
    rows = BVHParetoRow[]
    for (S, sense) in ((MOI.LessThan{Float64}, -1), (MOI.GreaterThan{Float64}, 1), (MOI.EqualTo{Float64}, 0))
        for con in all_constraints(copied, AffExpr, S)
            rhs = normalized_rhs(con)
            if haskey(link_index, con)
                if sense == 0
                    # split, so that the weight of |π| is linear in the coefficient selection
                    func = constraint_object(con).func
                    delete(copied, con)
                    push!(rows, BVHParetoRow(@constraint(copied, func <= rhs), :link, link_index[con], -1, 0.0))
                    push!(rows, BVHParetoRow(@constraint(copied, func >= rhs), :link, link_index[con], 1, 0.0))
                else
                    push!(rows, BVHParetoRow(con, :link, link_index[con], sense, 0.0))
                end
            elseif haskey(value_index, con)
                push!(rows, BVHParetoRow(con, :value, value_index[con], sense, 0.0))
            else
                push!(rows, BVHParetoRow(con, :fixed, 0, sense, rhs))
            end
        end
    end

    mu = @variable(copied, lower_bound = 0.0, base_name = "pareto_mu")
    for row in rows
        row.kind == :fixed && set_normalized_coefficient(row.con, mu, -row.rhs)
    end
    obj = objective_function(copied, AffExpr)
    C = Float64(JuMP.constant(obj))
    set_objective_function(copied, obj - C)
    return BVHPareto(copied, mu, rows, C)
end

"""No-good function `g(x)` of x̂ over `vars` at a (fractional) point `x`."""
_bvh_nogood_value(vars, xhat, x) = sum((xhat[v] > 0.5 ? 1.0 - x[v] : x[v] for v in vars); init=0.0)

"""
    _bvh_pareto_duals(P, sub, pareto, xhat, values, caps, D, time_left)

Solve the Pareto model `P` of `sub` at x̂ (dual objective `D` of the response
model) and return the selected dual solution `(D', πs, ws)` in the form of
`_bvh_assemble_cut`, or `nothing` if the model is not solved to optimality.
The objective `q'π` is

- `:core_point`: the cut value at the core point x°: `q` are the right-hand
  sides at x°, with the value rows at `O_k + (M_k - O_k) g_k(x°)`;
- `:coefficients`: minus the weighted absolute values of the duals of the rows
  with leader terms, `Σ_i |π_i| Σ|a_i| + Σ_k w_k (M_k - O_k) |nogood_k|`.
"""
function _bvh_pareto_duals(P::BVHPareto, sub::SubSolverBVH, pareto::BVHParetoContext, xhat, values, caps, D, time_left)
    model = P.model
    core = pareto.core
    tol = BVH_PARETO_TOL * max(1.0, abs(D))
    bhat = Vector{Float64}(undef, length(P.rows))
    for (i, row) in enumerate(P.rows)
        if row.kind == :link
            r = sub.response_rows[row.index]
            bhat[i] = _bvh_rhs(r, xhat)
            q = pareto.mode == :core_point ? _bvh_rhs(r, core) :
                -row.sense * sum((abs(a) for (_, a) in r.x_terms); init=0.0)
        elseif row.kind == :value
            member = sub.members[row.index]
            c0 = Float64(JuMP.constant(member.objective))
            bhat[i] = caps[row.index] - c0
            O = values[row.index]
            q = if !isnothing(member.dual_value)
                # dual bounds: the value row enters the cut as -w (λ'b(x) - c0); O_k(x°) is estimated by O_k
                pareto.mode == :core_point ? O - c0 : abs(O - c0) + 1.0
            else
                gap = max(member.bound - O, 0.0)
                pareto.mode == :core_point ? O + gap * _bvh_nogood_value(member.nogood, xhat, core) - c0 :
                    gap * length(member.nogood)
            end
        else
            bhat[i] = row.rhs
            q = pareto.mode == :core_point ? row.rhs : 0.0
        end
        row.kind == :fixed || set_normalized_coefficient(row.con, P.mu, -bhat[i])
        set_normalized_rhs(row.con, q)
    end
    set_objective_coefficient(model, P.mu, -(D - P.objective_constant - tol))
    status = _bvh_optimize!(model, time_left)
    status == MOI.OPTIMAL || return nothing

    πs = zeros(length(sub.response_rows))
    ws = zeros(length(sub.members))
    Dsel = P.objective_constant
    for (i, row) in enumerate(P.rows)
        π = dual(row.con)
        Dsel += π * bhat[i]
        row.kind == :link && (πs[row.index] += π)
        row.kind == :value && (ws[row.index] = -π)
    end
    return Dsel, πs, ws
end

"""Initial core point: 0.5 for binary leader variables, otherwise the middle of the bounds (or a finite bound, or 0)."""
function _bvh_initial_core(leader_vars)
    core = Dict{VariableRef,Float64}()
    for x in leader_vars
        lb, ub = _bvh_var_bounds(x)
        core[x] = isfinite(lb) && isfinite(ub) ? 0.5 * (lb + ub) : isfinite(lb) ? lb : isfinite(ub) ? ub : 0.0
    end
    return core
end

"""Move the core point halfway to the accepted leader decision x̂ (Papadakos)."""
function _bvh_update_core!(core, xhat)
    for (x, v) in core
        core[x] = 0.5 * (v + xhat[x])
    end
end

############ Bounds computed before the solve ############

"""Bounds of a master leader variable, as used in the relaxations below."""
function _bvh_var_bounds(x::VariableRef)
    is_binary(x) && return 0.0, 1.0
    lb = is_fixed(x) ? fix_value(x) : has_lower_bound(x) ? lower_bound(x) : -Inf
    ub = is_fixed(x) ? fix_value(x) : has_upper_bound(x) ? upper_bound(x) : Inf
    return lb, ub
end

"""
A copy of `model` in which the leader variables of `rows` are variables within
their bounds (the leader decision is relaxed). Returns the copy and its
reference map.
"""
function _bvh_relaxed_copy(model::JuMP.Model, rows::Vector{BVHRow}, factory)
    copied, refmap = copy_model(model)
    set_optimizer(copied, factory)
    set_silent(copied)
    xvars = Dict{VariableRef,VariableRef}()
    for row in rows
        con = refmap[row.con]
        for (x, a) in row.x_terms
            v = get!(xvars, x) do
                lb, ub = _bvh_var_bounds(x)
                @variable(copied, lower_bound = lb, upper_bound = ub)
            end
            set_normalized_coefficient(con, v, a)
        end
        set_normalized_rhs(con, row.rhs0)
    end
    return copied, refmap
end

"""Upper bound `M_k` on the objective of follower `member` over all leader decisions."""
function _bvh_follower_bound(member::BVHMember, factory)
    copied, refmap = _bvh_relaxed_copy(member.model, member.rows, factory)
    @objective(copied, Max, _remap(member.objective, refmap))
    optimize!(copied)
    status = termination_status(copied)
    status == MOI.OPTIMAL && return objective_value(copied)
    _bvh_infeasible(status) && status == MOI.INFEASIBLE && return 0.0   # the follower is never feasible
    error("BVH could not bound the objective of follower $(member.name) (status $(status)). " *
          "Provide an upper bound with set_follower_bound(F, M).")
end

"""A lower bound on the leader contribution of `sub` (`-Inf` if unbounded)."""
function _bvh_contribution_lower_bound(sub::SubSolverBVH, factory)
    copied, refmap = _bvh_relaxed_copy(sub.response, sub.response_rows, factory)
    for member in sub.members
        delete(copied, refmap[member.value_row])
    end
    optimize!(copied)
    status = termination_status(copied)
    status == MOI.OPTIMAL && return objective_value(copied)
    status == MOI.INFEASIBLE && return 0.0
    return -Inf
end

############ Solver ############

function _bvh_configure!(model::JuMP.Model, params, threads)
    set_silent(model)
    set_attribute(model, MOI.NumberOfThreads(), threads)
    if params.solver isa GurobiSolver
        set_optimizer_attribute(model, "InfUnbdInfo", 1)    # Farkas rays of infeasible LPs
        set_optimizer_attribute(model, "DualReductions", 0)
        set_optimizer_attribute(model, "FeasibilityTol", 1e-9)  # the value rows are tight at the follower optimum
        set_optimizer_attribute(model, "OptimalityTol", 1e-9)
        set_seed!(model, params.solver, get_seed(params))
    end
end

function _bvh_xhat(cb_data, master::BVHMaster)
    xhat = Dict{VariableRef,Float64}()
    for x in master.leader_vars
        v = callback_value(cb_data, x)
        xhat[x] = (is_binary(x) || is_integer(x)) ? round(v) : v
    end
    return xhat
end

_bvh_key(sub::SubSolverBVH, xhat) = (sub.name, Tuple(round(xhat[x]; digits=9) for x in sub.leader_vars))

function _bvh_constraint(master::BVHMaster, cut::BVHCut)
    rhs = AffExpr(cut.constant)
    for (x, c) in cut.coeffs
        add_to_expression!(rhs, c, x)
    end
    cut.feasibility && return @build_constraint(0 >= rhs)
    return @build_constraint(master.t[cut.sub] >= rhs)
end

function _bvh_violated(cut::BVHCut, t_value)
    cut.feasibility && return true
    return cut.value_at_xhat > t_value + BVH_VIOLATION_TOL * max(1.0, abs(cut.value_at_xhat))
end

"""Ask the master MIP solver to stop (Gurobi only; other solvers stop at their time limit)."""
function _bvh_request_termination!(cb_data, model)
    try
        cb_data isa Gurobi.CallbackData && Gurobi.GRBterminate(cb_data.model)
    catch err
        @error "Could not stop the BVH master: $(sprint(showerror, err))"
    end
    return nothing
end

_bvh_is_timeout(err) = err isa TimeoutException ||
    (err isa CompositeException && all(e -> e isa TaskFailedException && e.task.result isa TimeoutException, err.exceptions))

"""
Value of subsolver `sub` at x̂ from its cuts: `nothing` if a follower or the response problem is
infeasible, else the value of the optimality cut at x̂ (the response value ``D(\\hat x)``).
"""
_bvh_subvalue(subcuts::Vector{BVHCut}) =
    any(c -> c.feasibility, subcuts) ? nothing : first(subcuts).value_at_xhat

function _bvh_callback(cb_data, inst::Instance, cache::Dict, params::BVHparam, start, pareto=nothing;
                       subvalues::Dict=Dict(), verified=nothing)
    master::BVHMaster = inst.master
    callback_node_status(cb_data, master.model) == MOI.CALLBACK_NODE_STATUS_INTEGER || return
    sepatime = @elapsed begin
        xhat = _bvh_xhat(cb_data, master)
        msolkey = _solution_key(master, x -> xhat[x])
        subs = inst.subproblems
        cuts = Vector{Vector{BVHCut}}(undef, length(subs))
        todo = Int[]
        for (idx, sub) in enumerate(subs)
            key = _bvh_key(sub, xhat)
            haskey(cache, key) ? (cuts[idx] = cache[key]) : push!(todo, idx)
        end
        time_limit = params.runtime + BVH_SEPARATION_GRACE - (time() - start)
        separate(idx) = (cuts[idx] = bvh_separate(subs[idx], xhat, time_limit; pareto=pareto))
        # As in GBC, Gurobi accepts a candidate for which the callback adds no violated cut. If a
        # subsolver does not finish by the separation deadline, BVH adds the cuts of the others,
        # stops the master with status Timeout_Submodel and reports the best separated solution
        # (`_report_incumbent!`).
        timeout = false
        try
            if params.parallel_separation && length(todo) > 1
                # subsolver idx uses the solver environment of worker mod1(idx, n)
                # (`_assign_gurobi_bvh_worker_models!`), which must not be used by two tasks at once
                n = max(1, get(params.stats.data, "parallel_subsolver_workers_used", 1))
                worker_locks = [ReentrantLock() for _ in 1:n]
                @sync for idx in todo
                    Threads.@spawn lock(() -> separate(idx), worker_locks[mod1(idx, n)])
                end
            else
                foreach(separate, todo)
            end
        catch err
            _bvh_is_timeout(err) || rethrow()
            timeout = true
        end
        for idx in todo
            isassigned(cuts, idx) || continue
            cache[_bvh_key(subs[idx], xhat)] = cuts[idx]
            add_stat!(params.stats, "BVHSeparations", 1)
        end

        submitted = false
        for (idx, sub) in enumerate(subs)
            isassigned(cuts, idx) || continue
            _record_subvalue!(subvalues, msolkey, name(sub), _bvh_subvalue(cuts[idx]))
            for cut in cuts[idx]
                _bvh_violated(cut, callback_value(cb_data, master.t[name(sub)])) || continue
                MOI.submit(master.model, MOI.LazyConstraint(cb_data), _bvh_constraint(master, cut))
                add_stat!(params.stats, cut.feasibility ? "BVHFeasCuts" : "BVHOptCuts", 1)
                submitted = true
            end
        end
        t_values = Dict(name(sub) => callback_value(cb_data, master.t[name(sub)]) for sub in subs)
        _track_verified_solution!(cb_data, master, master.sub_names, t_values, subvalues, msolkey, verified)

        if timeout
            params.stats.data["BVHStatus"] = "Timeout_Submodel"
            params.stats.data["Opt_status_override"] = "Timeout_Submodel"
            _bvh_request_termination!(cb_data, master.model)
        elseif !submitted && !isnothing(pareto) && pareto.mode == :core_point
            # without a violated cut, Gurobi accepts x̂ as its new incumbent
            _bvh_update_core!(pareto.core, xhat)
        end
    end
    add_stat!(params.stats, "SepaTime", sepatime)
end

function _assign_gurobi_bvh_worker_models!(subs, solver::GurobiSolver, nworkers::Integer)
    for (idx, sub) in enumerate(subs)
        worker_id = mod1(idx, nworkers)
        for model in _bvh_models(sub)
            set_optimizer(model, () -> get_worker_optimizer(solver, worker_id))
        end
    end
end

function _bvh_pareto_stats!(params, pareto)
    isnothing(pareto) && return
    new_stat!(params.stats, "BVHParetoCuts", pareto.cuts[])
    new_stat!(params.stats, "BVHParetoFailures", pareto.failures[])
    new_stat!(params.stats, "BVHParetoTime", pareto.time[])
end

function solve_with_BVH!(inst::Instance, params::BVHparam)
    master::BVHMaster = inst.master
    subs = inst.subproblems
    start = time()
    new_stat!(params.stats, "Solver", "BVHSolver")
    new_stat!(params.stats, "time_limit", params.runtime)
    new_stat!(params.stats, "NSub", length(subs))
    new_stat!(params.stats, "BVHOptCuts", 0)
    new_stat!(params.stats, "BVHFeasCuts", 0)
    new_stat!(params.stats, "BVHSeparations", 0)
    new_stat!(params.stats, "SepaTime", 0.0)
    new_stat!(params.stats, "parallel_separation", params.parallel_separation)
    new_stat!(params.stats, "partial_decomposition", params.partial_decomposition)
    new_stat!(params.stats, "BVHFollowers", join((name(s) for s in subs), ", "))
    new_stat!(params.stats, "BVHDualBoundFollowers",
        join((m.name for s in subs for m in s.members if !isnothing(m.dual_value)), ", "))

    check(master, params)
    foreach(sub -> check(sub, params), subs)

    master_threads = resolve_nthreads!(params.stats, "threads_master", params.threads_master; context="the master MIP")
    sub_threads = resolve_nthreads!(params.stats, "threads_sub_con", params.threads_sub_con; context="the follower LPs")
    workers = params.parallel_separation ?
        _resolve_parallel_workers!(params.stats, params.parallel_subsolvers;
            master_threads=master_threads, sub_threads=sub_threads, context="BVH follower separation") : 1
    new_stat!(params.stats, "parallel_subsolver_workers_used", workers)
    if params.solver isa GurobiSolver && params.parallel_separation
        ensure_worker_envs!(params.solver, workers)
        _assign_gurobi_bvh_worker_models!(subs, params.solver, workers)
    end
    for sub in subs, model in _bvh_models(sub)
        _bvh_configure!(model, params, sub_threads)
    end
    new_stat!(params.stats, "BVHPareto", string(params.pareto))

    # follower bounds M_k and lower bounds on the contributions t
    factory = () -> get_next_optimizer(params.solver)
    pareto = nothing
    try
        for sub in subs
            for member in sub.members   # M_k only for the no-good form
                isnothing(member.bound) && isnothing(member.dual_value) && (member.bound = _bvh_follower_bound(member, factory))
            end
            lb = _bvh_contribution_lower_bound(sub, factory)
            if isfinite(lb)
                set_lower_bound(master.t[name(sub)], lb)
            elseif !params.partial_decomposition
                error("The leader contribution of BVH subsolver $(name(sub)) is unbounded below over the relaxed follower problems; use partial_decomposition = true.")
            end
        end
        if params.pareto != :none
            models = Dict{String,BVHPareto}()
            for (idx, sub) in enumerate(subs)
                pfactory = params.solver isa GurobiSolver && params.parallel_separation ?
                    (() -> get_worker_optimizer(params.solver, mod1(idx, workers))) : factory
                P = _bvh_pareto_model(sub, pfactory)
                isnothing(P) && continue
                _bvh_configure!(P.model, params, sub_threads)
                models[name(sub)] = P
            end
            pareto = BVHParetoContext(params.pareto, models, _bvh_initial_core(master.leader_vars),
                Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Float64}(0.0))
        end
    catch err
        @error "BVH setup failed: $(sprint(showerror, err))"
        new_stat!(params.stats, "BVHStatus", "Terminate")
        new_stat!(params.stats, "Opt_status", "Error")
        record_solver_error!(params.stats, err)
        return nothing
    end
    new_stat!(params.stats, "BVHSetupTime", time() - start)

    model = master.model
    if should_write_output_logs(params)
        try
            write_to_file(model, joinpath(params.output_folder_path, "bvh_master.$(params.file_format_output)"))
        catch err
            @error "Could not write the BVH master to $(params.output_folder_path): $(err)"
        end
    end
    set_time_limit_sec(model, max(params.runtime - (time() - start), 1e-3))
    set_attribute(model, MOI.NumberOfThreads(), master_threads)
    set_seed!(model, params.solver, get_seed(params))
    set_silent(model)
    cache = Dict{Any,Vector{BVHCut}}()
    subvalues = Dict()   # per master solution and subsolver: its value, or `nothing` if infeasible
    verified = _new_verified_record(model)
    master.incumbent_override[] = nothing
    # Gurobi may call the callback from several master threads; it owns the caches and follower models
    callback_lock = ReentrantLock()
    set_attribute(model, MOI.LazyConstraintCallback(), cb -> lock(callback_lock) do
        _bvh_callback(cb, inst, cache, params, start, pareto; subvalues=subvalues, verified=verified)
    end)

    try
        optimize!(model)
    catch err
        _bvh_pareto_stats!(params, pareto)
        if err isa TimeoutException
            new_stat!(params.stats, "BVHStatus", "Timeout_Submodel")
            new_stat!(params.stats, "Opt_status", "Timelimit")
        else
            @error "BVH solver failed: $(sprint(showerror, err))"
            new_stat!(params.stats, "BVHStatus", "Terminate")
            new_stat!(params.stats, "Opt_status", "Error")
            record_solver_error!(params.stats, err)
        end
        new_stat!(params.stats, "runtime", time() - start)
        return nothing
    end

    _bvh_pareto_stats!(params, pareto)
    status = termination_status(model)
    set_optimization_status_stats(status, params)
    new_stat!(params.stats, "runtime", time() - start)
    optimal = _proven_optimal(model, params.stats)
    reported = nothing
    if primal_status(model) == MOI.FEASIBLE_POINT
        # without proven optimality, the incumbent may not have been separated
        reported = optimal ? objective_value(model) :
            _report_incumbent!(master, master.t, master.sub_names, subvalues, verified, params; solver="BVH")
        if !isnothing(reported)
            new_stat!(params.stats, "Opt", reported)
            print_solution_to_file(reported, Dict(JuMP.name(x) => _reported_value(master, x) for x in master.leader_vars), params)
        end
    end
    try
        new_stat!(params.stats, "gap", optimal ? JuMP.relative_gap(model) :
                                       isnothing(reported) ? Inf : _reported_relative_gap(model, reported))
    catch
        new_stat!(params.stats, "gap", Inf)
    end
    try
        new_stat!(params.stats, "BNodes", MOI.get(model, MOI.NodeCount()))
    catch
        new_stat!(params.stats, "BNodes", Inf)
    end
    return nothing
end
