# Compile a JuBiCModel into the objects of JuBiC Core and AddOn.
#
# Compilation always works on *copies* of the user's JuMP models, so one
# JuBiCModel can be solved repeatedly and with different solvers.

"""
Result of compiling a model for one solver.

- `instance`: the Core/AddOn `Instance`.
- `leader_map`: user leader variable => compiled variable (if values can be read back).
- `objective_offset`: constant added to the solver's objective to obtain the
  model objective (in minimization form), for solvers that drop constants.
"""
struct CompiledModel
    instance::Instance
    leader_map::Dict{VariableRef,VariableRef}
    objective_offset::Float64
end

############ Expression and model copying ############

function _remap(expr::GenericAffExpr, refmap)
    out = AffExpr(Float64(JuMP.constant(expr)))
    for (var, coef) in expr.terms
        add_to_expression!(out, Float64(coef), refmap[var])
    end
    return out
end

"""
Copy all variables and linear constraints of `src` into `target`. With
`relax = true`, integrality is dropped (binaries become [0,1] variables).
Returns the variable map src => target.
"""
function _copy_block!(target, src::JuMP.Model; relax::Bool, prefix::String="")
    vmap = Dict{VariableRef,Any}()
    for var in all_variables(src)
        name = prefix * JuMP.name(var)
        lb = has_lower_bound(var) ? lower_bound(var) : (is_binary(var) ? 0.0 : -Inf)
        ub = has_upper_bound(var) ? upper_bound(var) : (is_binary(var) ? 1.0 : Inf)
        if is_fixed(var)
            lb = ub = fix_value(var)
        end
        if !relax && is_binary(var)
            nv = @variable(target, base_name = name, binary = true)
        elseif !relax && is_integer(var)
            nv = @variable(target, base_name = name, integer = true, lower_bound = lb, upper_bound = ub)
        else
            nv = @variable(target, base_name = name, lower_bound = lb, upper_bound = ub)
        end
        vmap[var] = nv
    end
    for (F, S) in list_of_constraint_types(src)
        F == AffExpr || continue
        for con in all_constraints(src, F, S)
            obj = constraint_object(con)
            func = _remap(obj.func, vmap)
            set = obj.set
            if set isa MOI.LessThan
                @constraint(target, func <= set.upper)
            elseif set isa MOI.GreaterThan
                @constraint(target, func >= set.lower)
            elseif set isa MOI.EqualTo
                @constraint(target, func == set.value)
            elseif set isa MOI.Interval
                @constraint(target, func >= set.lower)
                @constraint(target, func <= set.upper)
            end
        end
    end
    return vmap
end

function _copy_leader(m::JuBiCModel, optimizer)
    leader, refmap = copy_model(m.leader)
    set_optimizer(leader, optimizer)
    set_silent(leader)
    leader_obj, _ = _split_upper_objective(m)
    @objective(leader, Min, _remap(leader_obj, refmap))
    leader_map = Dict{VariableRef,VariableRef}(var => refmap[var] for var in all_variables(m.leader))
    return leader, leader_map
end

function _resources_and_links(m::JuBiCModel, leader_map)
    A = _narrow(_all_resources(m))
    T = eltype(A)
    link = Dict{T,VariableRef}(a => leader_map[_leader_link_var(m, a)] for a in A)
    return A, link
end

"""
Copy of a follower model with objective `min c`, plus its y variables, r and c.
`refmaps`, if given, receives the map from the user's to the copied variables.
"""
function _copy_follower(f::FollowerData, r::AffExpr, optimizer; refmaps=nothing)
    fm, refmap = copy_model(f.model)
    isnothing(refmaps) || (refmaps[f.name] = refmap)
    set_optimizer(fm, optimizer)
    set_silent(fm)
    c = _remap(_follower_objective(f), refmap)
    @objective(fm, Min, c)
    A = _narrow(f.resources)
    y = Dict(a => refmap[f.links[a][1]] for a in A)
    return fm, A, y, _remap(r, refmap), c
end

############ big-M ############

function _big_m_function(m::JuBiCModel, f::FollowerData)
    if !isnothing(f.big_m)
        return f.big_m
    elseif !isnothing(m.big_m)
        global_big_m = m.big_m
        follower_name = f.name
        return a -> global_big_m(a, follower_name)
    end
    return nothing
end

"""
Callable big-M for `BlCMaster`: `(a, follower)` and `(a, follower, cost, x)`.
Resources a follower is not linked to get the coefficient 0 (see `_pad_follower`).
"""
struct _MasterBigM <: Function
    by_follower::Dict{String,Function}
    own::Dict{String,Set{Any}}
end

function (b::_MasterBigM)(a, sub)
    a in b.own[sub] || return 0.0
    big_m = b.by_follower[sub]
    applicable(big_m, a) && return big_m(a)
    throw(ArgumentError("The big-M function of follower $(sub) has no method big_m(a)."))
end

function (b::_MasterBigM)(a, sub, cost, x_values)
    a in b.own[sub] || return 0.0
    big_m = b.by_follower[sub]
    applicable(big_m, a, cost, x_values) && return big_m(a, cost, x_values)
    return big_m(a)
end

"""Callable big-M for `BlCMaster` whose follower functions are all cost-aware (no 2-argument method)."""
struct _MasterBigMCostAware <: Function
    by_follower::Dict{String,Function}
    own::Dict{String,Set{Any}}
end

(b::_MasterBigMCostAware)(a, sub, cost, x_values) = a in b.own[sub] ? b.by_follower[sub](a, cost, x_values) : 0.0

function _master_big_m(m::JuBiCModel)
    by_follower = Dict{String,Function}(f.name => _big_m_function(m, f) for f in m.followers)
    own = Dict{String,Set{Any}}(f.name => Set{Any}(f.resources) for f in m.followers)
    if all(f -> applicable(by_follower[f.name], first(f.resources)), m.followers)
        return _MasterBigM(by_follower, own)
    end
    return _MasterBigMCostAware(by_follower, own)
end

############ Padding followers to all resources (BlC) ############
#
# BlC forms each cut over all resources of the model. A follower that is not
# linked to a resource gets a dummy linking variable fixed to 0: it never uses
# the resource, so the resource's term vanishes from the follower's cuts.
# User functions (big-M, custom subsolvers) never see the dummy resources.

"""A big-M function that returns 0 for resources the follower is not linked to."""
struct _PaddedBigM <: Function
    big_m::Function
    own::Set{Any}
end

(b::_PaddedBigM)(a) = a in b.own ? b.big_m(a) : 0.0
(b::_PaddedBigM)(a, cost, x_values) =
    !(a in b.own) ? 0.0 :
    applicable(b.big_m, a, cost, x_values) ? b.big_m(a, cost, x_values) : b.big_m(a)

"""Add a dummy binary linking variable fixed to 0 to `fm` for every resource missing in `y`."""
function _pad_follower(fm, y::AbstractDict, all_A::Vector)
    padded = Dict{eltype(all_A),Any}()
    for a in all_A
        padded[a] = haskey(y, a) ? y[a] : @variable(fm, base_name = "pad_$(a)", binary = true, upper_bound = 0.0)
    end
    return all_A, padded
end

"""Wrap a custom subsolver function so that it only sees the follower's own resources."""
function _pad_oracle(f, own::Vector)
    isnothing(f) && return nothing
    return function (q::FollowerQuery{T}) where {T}
        inner = FollowerQuery{eltype(own)}(q.follower_weight, q.leader_weight,
            Dict{eltype(own),Float64}(a => q.resource_costs[a] for a in own),
            Dict{eltype(own),Bool}(a => q.available[a] for a in own), q.time_limit)
        response = f(inner)
        response.feasible || return response
        used = copy(response.used)
        for a in keys(q.available)
            haskey(used, a) || (used[a] = 0.0)
        end
        return FollowerResponse(response.feasible, used, response.blocked,
            response.follower_objective, response.leader_objective)
    end
end

############ Transformation of general linking constraints ############
#
# GBC and StrongDuality need linking constraints of the basic form
# `u <= v` (u a binary follower variable, v a binary leader variable). General
# linking constraints (stored as written, see `add_linking_constraint!`) are
# transformed exactly on a copy of the model:
#
# Integer variables with bounds in [0, 1] count as binary and are declared
# binary in the copy.
#
# - One binary follower variable y and one leader variable x (any coefficients,
#   `<=`, `>=` or `==`): every infeasible point (y0, x0) of the constraint is
#   excluded by one linking `u <= v`, with u = y if y0 = 1 else 1 - y, and
#   v = x if x0 = 0 else 1 - x. Resource keys: `a` for `y <= x`, and
#   `(a, :y_compl)`, `(a, :x_compl)`, `(a, :y_compl_x_compl)` for the others.
# - Otherwise: every leader variable x of the constraint gets a binary follower
#   copy x_c, linked by `x_c <= x` (key `(x, :copy)`) and `1 - x_c <= 1 - x`
#   (key `(x, :copy_compl)`); the two links force x_c = x. The constraint is
#   added to the follower with x replaced by x_c.
#
# The complements are binary variables fixed by `x + (1 - x) == 1` (leader) and
# `y + (1 - y) == 1` (follower).

const _LINK_KEY_SUFFIX = Dict((1, 0) => nothing, (0, 0) => :y_compl, (1, 1) => :x_compl, (0, 1) => :y_compl_x_compl)

"""Complements and copies created while transforming one model."""
struct _LinkingCache
    leader_complements::Dict{VariableRef,VariableRef}                   # x => 1 - x
    follower_complements::Dict{Tuple{String,VariableRef},VariableRef}   # (follower, y) => 1 - y
    copies::Dict{Tuple{String,VariableRef},VariableRef}                 # (follower, x) => follower copy of x
end
_LinkingCache() = _LinkingCache(Dict(), Dict(), Dict())

function _leader_complement!(t::JuBiCModel, cache::_LinkingCache, x::VariableRef)
    return get!(cache.leader_complements, x) do
        xbar = @variable(t.leader, base_name = JuMP.name(x) * "_compl", binary = true)
        @constraint(t.leader, x + xbar == 1)
        xbar
    end
end

function _follower_complement!(g::FollowerData, cache::_LinkingCache, y::VariableRef)
    return get!(cache.follower_complements, (g.name, y)) do
        ybar = @variable(g.model, base_name = JuMP.name(y) * "_compl", binary = true)
        @constraint(g.model, y + ybar == 1)
        ybar
    end
end

function _follower_copy!(t::JuBiCModel, g::FollowerData, cache::_LinkingCache, x::VariableRef)
    return get!(cache.copies, (g.name, x)) do
        xc = @variable(g.model, base_name = JuMP.name(x) * "_copy", binary = true)
        xbarc = @variable(g.model, base_name = JuMP.name(x) * "_compl_copy", binary = true)
        @constraint(g.model, xc + xbarc == 1)
        _add_link!(t, g, (x, :copy), xc, x)
        _add_link!(t, g, (x, :copy_compl), xbarc, _leader_complement!(t, cache, x))
        xc
    end
end

function _satisfies(value::Float64, sense::Symbol; tol=1e-9)
    sense == :le && return value <= tol
    sense == :ge && return value >= -tol
    return abs(value) <= tol
end

"""Add the general linking constraint `func <sense> 0` (in variables of `t` and `g`) in the basic form."""
function _transform_general_link!(t::JuBiCModel, g::FollowerData, cache::_LinkingCache, key, func::AffExpr, sense::Symbol)
    ys = [v for v in keys(func.terms) if JuMP.owner_model(v) === g.model]
    xs = [v for v in keys(func.terms) if JuMP.owner_model(v) === t.leader]
    if length(ys) == 1 && length(xs) == 1 && is_binary(ys[1])
        y, x = ys[1], xs[1]
        a, b, c = func.terms[y], func.terms[x], JuMP.constant(func)
        for (y0, x0) in ((1, 0), (0, 0), (1, 1), (0, 1))
            _satisfies(a * y0 + b * x0 + c, sense) && continue
            u = y0 == 1 ? y : _follower_complement!(g, cache, y)
            v = x0 == 0 ? x : _leader_complement!(t, cache, x)
            suffix = _LINK_KEY_SUFFIX[(y0, x0)]
            _add_link!(t, g, isnothing(suffix) ? key : (key, suffix), u, v)
        end
        return nothing
    end
    copied = AffExpr(JuMP.constant(func))
    for (var, coef) in func.terms
        add_to_expression!(copied, coef, var in xs ? _follower_copy!(t, g, cache, var) : var)
    end
    sense == :le ? @constraint(g.model, copied <= 0) :
    sense == :ge ? @constraint(g.model, copied >= 0) : @constraint(g.model, copied == 0)
    return nothing
end

"""Declare integer variables with bounds in [0, 1] binary."""
function _binarize!(model::JuMP.Model)
    for v in all_variables(model)
        if !is_binary(v) && _is_binary_valued(v)
            unset_integer(v)
            set_binary(v)
        end
    end
end

"""Whether `m` has general linking constraints, or links with integer variables bounded in [0, 1]."""
_needs_transformation(m::JuBiCModel) = any(m.followers) do f
    !isempty(f.general_links) || any(a -> !all(is_binary, f.links[a]), f.resources)
end

"""
    _direct_linking_model(m) -> (model, variable map)

A copy of `m` in which integer variables with bounds in [0, 1] are binary and
all general linking constraints are transformed into the basic form `u <= v`,
and the map from the variables of `m` to the variables of the copy. Returns
`(m, nothing)` if nothing needs to be changed. The user's model is never
modified.
"""
function _direct_linking_model(m::JuBiCModel)
    _needs_transformation(m) || return m, nothing
    t = JuBiCModel(solver=m.solver)
    t.leader, leader_ref = copy_model(m.leader)
    _binarize!(t.leader)
    vmap = Dict{VariableRef,VariableRef}(v => leader_ref[v] for v in all_variables(m.leader))
    for f in m.followers
        g = FollowerData(f.name)
        g.model, follower_ref = copy_model(f.model)
        _binarize!(g.model)
        merge!(vmap, Dict(v => follower_ref[v] for v in all_variables(f.model)))
        g.objective_sense, g.objective, g.has_objective = f.objective_sense, _remap(f.objective, vmap), f.has_objective
        g.subsolver, g.bilevel_subsolver, g.big_m = f.subsolver, f.bilevel_subsolver, f.big_m
        g.subsolver_zero_leader_weight = f.subsolver_zero_leader_weight
        g.value_bound = f.value_bound
        push!(t.followers, g)
        for a in f.resources
            y, x = f.links[a]
            _add_link!(t, g, a, vmap[y], vmap[x])
        end
    end
    t.upper_sense, t.upper_objective, t.has_upper_objective = m.upper_sense, _remap(m.upper_objective, vmap), m.has_upper_objective
    t.big_m = m.big_m
    append!(t.couplings, [(key, _remap(func, vmap), sense) for (key, func, sense) in m.couplings])
    cache = _LinkingCache()
    for (f, g) in zip(m.followers, t.followers), (key, func, sense) in f.general_links
        _transform_general_link!(t, g, cache, key, _remap(func, vmap), sense)
    end
    return t, vmap
end

_needs_direct_linking(::Union{GBC,BlC,StrongDuality}) = true
_needs_direct_linking(::AbstractJuBiCSolver) = false

"""
    compile_model(model, solver, report, wrapper) -> CompiledModel

Compile `model` for `solver`. For GBC and StrongDuality, general linking
constraints are transformed into the interdiction form first; BlC accepts only
the interdiction form. The leader map refers to the user's variables.
"""
function compile_model(m::JuBiCModel, s::AbstractJuBiCSolver, report::CompatibilityReport, wrapper::SolverWrapper)
    _needs_direct_linking(s) || return compile(m, s, report, wrapper)
    b = _ReportBuilder()
    _check_binary_linking!(b, m, s)
    s isa BlC && _check_interdiction_linking!(b, m, s)
    isempty(b.issues) || throw(ArgumentError(join((i.message for i in b.issues), "\n")))
    t, vmap = _direct_linking_model(m)
    isnothing(vmap) && return compile(m, s, report, wrapper)
    compiled = compile(t, s, report, wrapper)
    leader_map = Dict{VariableRef,VariableRef}(v => compiled.leader_map[vmap[v]] for v in all_variables(m.leader)
                                               if haskey(compiled.leader_map, vmap[v]))
    return CompiledModel(compiled.instance, leader_map, compiled.objective_offset)
end

############ Compilation per solver ############

"""
    compile(model::JuBiCModel, solver, report::CompatibilityReport) -> CompiledModel

Build the Core/AddOn instance for `solver`. Assumes `report` is compatible.
"""
function compile(m::JuBiCModel, s::GBC, report::CompatibilityReport, wrapper::SolverWrapper)
    optimizer = () -> get_next_optimizer(wrapper)
    leader, leader_map = _copy_leader(m, optimizer)
    A, link = _resources_and_links(m, leader_map)
    _, r_terms = _split_upper_objective(m)

    subs = Any[]
    for f in m.followers
        if s.big_m_with_lc
            # Bilevel separation through the custom bilevel subsolver; single-level
            # queries through the custom subsolver or the follower's JuMP model.
            single = isnothing(f.subsolver) ? _jump_follower_oracle(f, r_terms[f.name], optimizer) : f.subsolver
            push!(subs, SubSolverOracle(f.name, _narrow(f.resources), single, f.bilevel_subsolver; zero_leader_weight=f.subsolver_zero_leader_weight))
        elseif isnothing(f.subsolver)
            fm, fA, y, r, c = _copy_follower(f, r_terms[f.name], optimizer)
            push!(subs, SubSolverJuMP(f.name, fm, fA, y, r, c))
        else
            push!(subs, SubSolverOracle(f.name, _narrow(f.resources), f.subsolver; zero_leader_weight=f.subsolver_zero_leader_weight))
        end
    end

    partial = nothing
    if s.partial_decomposition
        partial = function (master_model::JuMP.Model, subObj)
            for f in m.followers
                _follower_has_model(f) || continue
                vmap = _copy_block!(master_model, f.model; relax=true, prefix="pd_$(f.name)_")
                for a in f.resources
                    @constraint(master_model, vmap[f.links[a][1]] <= link[a])
                end
                # `>=` (not `==`): the relaxation only bounds subObj from below. An
                # equality would turn the small numerical safety margin of GBC
                # cuts into master infeasibility.
                @constraint(master_model, subObj[f.name] >= _remap(r_terms[f.name], vmap))
            end
        end
    end

    master = Master(leader, A, link, [f.name for f in m.followers], partial)
    return CompiledModel(Instance(master, subs), leader_map, 0.0)
end

"""Add the coupling constraints of `m` to `target`, with `vmap` mapping the user's variables."""
function _add_couplings!(target, m::JuBiCModel, vmap)
    for (_, func, sense) in m.couplings
        _add_sense_constraint!(target, _remap(func, vmap), sense)
    end
end

"""Build the high-point relaxation: leader + all follower blocks with linking + coupling constraints."""
function _build_hpr(m::JuBiCModel, optimizer)
    hpr, leader_map = _copy_leader(m, optimizer)
    A, link = _resources_and_links(m, leader_map)
    _, r_terms = _split_upper_objective(m)
    leader_obj = objective_function(hpr)
    c_terms = Dict{String,AffExpr}()
    all_vars = Dict{VariableRef,Any}(leader_map)
    for f in m.followers
        vmap = _copy_block!(hpr, f.model; relax=false, prefix="hpr_$(f.name)_")
        merge!(all_vars, vmap)
        for a in f.resources
            @constraint(hpr, vmap[f.links[a][1]] <= link[a])
        end
        add_to_expression!(leader_obj, _remap(r_terms[f.name], vmap))
        c_terms[f.name] = _remap(_follower_objective(f), vmap)
    end
    _add_couplings!(hpr, m, all_vars)
    @objective(hpr, Min, leader_obj)
    return hpr, leader_map, A, link, r_terms, c_terms
end

function compile(m::JuBiCModel, s::BlC, report::CompatibilityReport, wrapper::SolverWrapper)
    optimizer = () -> get_next_optimizer(wrapper)
    hpr, leader_map, A, link, r_terms, c_terms = _build_hpr(m, optimizer)
    names = [f.name for f in m.followers]
    mode = report.decisions[:blc_mode]

    # every follower is padded to all resources (see _pad_follower)
    padded_jump(f) = begin
        fm, _, y, r, c = _copy_follower(f, r_terms[f.name], optimizer)
        pA, py = _pad_follower(fm, y, A)
        (fm, pA, py, r, c)
    end
    own(f) = _narrow(f.resources)

    subs = Any[]
    if mode == :user
        for f in m.followers
            if isnothing(f.subsolver)
                push!(subs, SubSolverJuMP(f.name, padded_jump(f)...))
            else
                push!(subs, SubSolverOracle(f.name, A, _pad_oracle(f.subsolver, own(f)); zero_leader_weight=f.subsolver_zero_leader_weight))
            end
        end
        master = BlCMaster(hpr, A, link, _master_big_m(m), names, c_terms)
    else
        for f in m.followers
            choice = report.decisions[Symbol("bilevel_subsolver_", f.name)]
            if choice == :custom
                push!(subs, SubSolverOracle(f.name, A, _pad_oracle(f.subsolver, own(f)), _pad_oracle(f.bilevel_subsolver, own(f)); zero_leader_weight=f.subsolver_zero_leader_weight))
            elseif choice == :jump
                big_m = _PaddedBigM(_big_m_function(m, f), Set{Any}(f.resources))
                push!(subs, SubSolverBlCJuMP(f.name, padded_jump(f)..., big_m))
            else
                push!(subs, _mibs_follower(f, r_terms[f.name], optimizer; all_resources=A))
            end
        end
        second_level = Dict{String,AffExpr}(name => c_terms[name] for name in names)
        master = BlCLagMaster(hpr, A, link, names, second_level)
    end
    return CompiledModel(Instance(master, subs), leader_map, 0.0)
end

"""
    _jump_follower_oracle(f, r, optimizer)

A single-level subsolver function (see `FollowerQuery`) that answers queries by
solving a copy of follower `f`'s JuMP model.
"""
function _jump_follower_oracle(f::FollowerData, r::AffExpr, optimizer)
    fm, A, y, r_copy, c = _copy_follower(f, r, optimizer)
    return function (q::FollowerQuery)
        fixes = [@constraint(fm, y[a] == 0) for a in A if !q.available[a]]
        try
            k_term = sum((q.resource_costs[a] * y[a] for a in A); init=zero(AffExpr))
            @objective(fm, Min, q.follower_weight * c + q.leader_weight * r_copy + k_term)
            set_time_limit_sec(fm, max(q.time_limit, 1e-3))
            optimize!(fm)
            status = termination_status(fm)
            status in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED) && return infeasible_response()
            status == MOI.TIME_LIMIT && throw(TimeoutException("Time limit in the JuMP model of follower $(f.name)."))
            status == MOI.OPTIMAL || error("The JuMP model of follower $(f.name) terminated with status $(status).")
            return FollowerResponse(
                used=Dict(a => JuMP.value(y[a]) for a in A),
                follower_objective=JuMP.value(c),
                leader_objective=JuMP.value(r_copy),
            )
        finally
            foreach(con -> delete(fm, con), fixes)
        end
    end
end

"""A `SubSolverMiBS` for follower `f`: the follower in the lower level, r in the upper level."""
function _mibs_follower(f::FollowerData, r::AffExpr, optimizer; all_resources=nothing)
    bm = BilevelJuMP.BilevelModel(optimizer)
    vmap = _add_bilevel_block!(Lower(bm), f.model, BilevelJuMPMap()).variables
    r_bm = _remap_bilevel(r, vmap)
    c_bm = _remap_bilevel(_follower_objective(f), vmap)
    @objective(Upper(bm), Min, r_bm)
    @objective(Lower(bm), Min, c_bm)
    set_silent(bm)
    A = _narrow(f.resources)
    y = Dict(a => vmap[f.links[a][1]] for a in A)
    if !isnothing(all_resources)    # BlC: pad to all resources (see _pad_follower)
        A, y = _pad_follower(Lower(bm), y, all_resources)
    end
    return SubSolverMiBS(f.name, bm, A, y, r_bm, c_bm)
end

function compile(m::JuBiCModel, s::StrongDuality, report::CompatibilityReport, wrapper::SolverWrapper)
    optimizer = () -> get_next_optimizer(wrapper)
    leader, leader_map = _copy_leader(m, optimizer)
    _, link = _resources_and_links(m, leader_map)
    _, r_terms = _split_upper_objective(m)
    subs = Any[]
    refmaps = Dict{String,Any}()
    for f in m.followers
        fm, fA, y, r, c = _copy_follower(f, r_terms[f.name], optimizer; refmaps=refmaps)
        relax_integrality(fm)   # exact only if the follower's LP relaxation is integral
        push!(subs, SubSolverJuMP(f.name, fm, fA, y, r, c))
    end
    big_m_by_follower = Dict{String,Any}(f.name => _big_m_function(m, f) for f in m.followers)
    big_m = (a, follower) -> big_m_by_follower[follower](a)
    # coupling constraints on the primal follower variables of the reformulation
    add_couplings = function (mip, x_master, block_data)
        all_vars = Dict{VariableRef,Any}(leader_map)
        for (f, block) in zip(m.followers, block_data), var in all_variables(f.model)
            all_vars[var] = block.primal_var_map[refmaps[f.name][var]]
        end
        _add_couplings!(mip, m, all_vars)
    end
    instance = build_strong_duality_mip_instance(leader, link, subs, big_m;
        product_mode=s.product, copy_master=false, verbose=false,
        block_callback=isempty(m.couplings) ? nothing : add_couplings)
    return CompiledModel(instance, leader_map, 0.0)
end

############ BVH ############
#
# Every connected component of the coupling graph (see `_coupling_components`)
# becomes one BVH subsolver, named by its followers joined with "+". Linking and
# coupling constraints are added in the form lhs(y) <sense> rhs0 - Σ a x with the
# leader variables on the right-hand side (`BVHRow`). Only leader variable names
# of the master appear in the rows, so the cuts are built in master variables.

"""
Add `func <sense> 0` (follower variables mapped by `ymap`, leader variables kept
as master variables `leader_map[x]`) to `model` as a `BVHRow`.
"""
function _bvh_row!(model, m::JuBiCModel, func::AffExpr, sense::Symbol, ymap, leader_map)
    lhs = AffExpr(0.0)
    x_terms = Tuple{VariableRef,Float64}[]
    for (v, coef) in func.terms
        if _owner_label(m, v) === :leader
            push!(x_terms, (leader_map[v], Float64(coef)))
        else
            add_to_expression!(lhs, Float64(coef), ymap[v])
        end
    end
    rhs0 = -Float64(JuMP.constant(func))
    con = sense == :le ? @constraint(model, lhs <= rhs0) :
          sense == :ge ? @constraint(model, lhs >= rhs0) : @constraint(model, lhs == rhs0)
    return BVHRow(con, rhs0, x_terms)
end

"""The linking constraints of follower `f` as `func <sense> 0`."""
_bvh_linking(f::FollowerData) = vcat(
    [(1.0 * f.links[a][1] - f.links[a][2], :le) for a in f.resources],
    [(func, sense) for (_, func, sense) in f.general_links],
)

"""The keys of the linking constraints of follower `f`, in the order of `_bvh_linking`."""
_bvh_linking_keys(f::FollowerData) = vcat(collect(f.resources), [a for (a, _, _) in f.general_links])

function _bvh_member(m::JuBiCModel, f::FollowerData, response, rmap, leader_map, optimizer;
                     leader=nothing, dual_bounds::Bool=false)
    fm, refmap = copy_model(f.model)
    set_optimizer(fm, optimizer)
    set_silent(fm)
    c = _remap(_follower_objective(f), refmap)
    @objective(fm, Min, c)
    rows = [_bvh_row!(fm, m, func, sense, refmap, leader_map) for (func, sense) in _bvh_linking(f)]
    nogood = unique(x for row in rows for (x, _) in row.x_terms)
    resources = Dict{Any,VariableRef}(a => leader_map[x] for (a, x) in _bvh_resources(m, f))
    value_row = @constraint(response, _remap(_follower_objective(f), rmap) <= 0)
    dual_value = nothing
    if dual_bounds
        # the big-M values of the follower bound the duals of its linking constraints
        big_m = _big_m_function(m, f)
        bounds = [isempty(row.x_terms) ? Inf : Float64(big_m(a)) for (row, a) in zip(rows, _bvh_linking_keys(f))]
        dual_value = _bvh_dual_block!(leader, fm, rows, bounds, c, f.name)
    end
    return BVHMember(f.name, fm, rows, c, f.subsolver, resources, value_row, nogood, f.value_bound, dual_value)
end

function compile(m::JuBiCModel, s::BVH, report::CompatibilityReport, wrapper::SolverWrapper)
    optimizer = () -> get_next_optimizer(wrapper)
    leader, leader_map = _copy_leader(m, optimizer)
    _, r_terms = _split_upper_objective(m)
    groups = _coupling_components(m)
    group_of = Dict(m.followers[i].name => g for (g, group) in enumerate(groups) for i in group)

    subs = SubSolverBVH[]
    t = Dict{String,VariableRef}()
    master_obj = objective_function(leader)
    for (g, group) in enumerate(groups)
        fs = m.followers[group]
        sub_name = join((f.name for f in fs), "+")
        response = JuMP.Model(optimizer)
        set_silent(response)
        rmap = Dict{VariableRef,Any}()
        response_rows = BVHRow[]
        members = BVHMember[]
        leader_contribution = AffExpr(0.0)
        for f in fs
            vmap = _copy_block!(response, f.model; relax=false, prefix="$(f.name)_")
            merge!(rmap, vmap)
            append!(response_rows, [_bvh_row!(response, m, func, sense, vmap, leader_map) for (func, sense) in _bvh_linking(f)])
            add_to_expression!(leader_contribution, _remap(r_terms[f.name], vmap))
            push!(members, _bvh_member(m, f, response, vmap, leader_map, optimizer;
                leader=leader, dual_bounds=f.name in get(report.decisions, :dual_bounds, String[])))
        end
        for (_, func, sense) in m.couplings
            f = first(l for l in (_owner_label(m, v) for v in keys(func.terms)) if l isa FollowerData)
            group_of[f.name] == g || continue
            push!(response_rows, _bvh_row!(response, m, func, sense, rmap, leader_map))
        end
        @objective(response, Min, leader_contribution)
        leader_vars = unique(x for row in vcat(response_rows, [r for mb in members for r in mb.rows]) for (x, _) in row.x_terms)
        push!(subs, SubSolverBVH(sub_name, members, response, response_rows, leader_vars))
        t[sub_name] = @variable(leader, base_name = "bvh_t[$(sub_name)]")
        add_to_expression!(master_obj, t[sub_name])
    end
    @objective(leader, Min, master_obj)

    # initial master of the paper: follower, linking and coupling constraints with t >= r(y)
    if s.partial_decomposition
        all_vars = Dict{VariableRef,Any}(leader_map)
        contribution = Dict(name => AffExpr(0.0) for name in keys(t))
        for (g, group) in enumerate(groups), f in m.followers[group]
            vmap = _copy_block!(leader, f.model; relax=false, prefix="pd_$(f.name)_")
            merge!(all_vars, vmap)
            for (func, sense) in _bvh_linking(f)
                _add_sense_constraint!(leader, _remap(func, all_vars), sense)
            end
            add_to_expression!(contribution[subs[g].name], _remap(r_terms[f.name], vmap))
        end
        _add_couplings!(leader, m, all_vars)
        for (name, expr) in contribution
            @constraint(leader, t[name] >= expr)
        end
    end

    master_leader_vars = unique(x for sub in subs for x in sub.leader_vars)
    master = BVHMaster(leader, t, master_leader_vars, [sub.name for sub in subs])
    return CompiledModel(Instance(master, subs), leader_map, 0.0)
end

"""
MibS gets the model as written (see `to_bileveljump`). The upper objective is
minimized without its constant, which MibS ignores and which is added back
afterwards.
"""
function compile(m::JuBiCModel, s::MibS, report::CompatibilityReport, wrapper::SolverWrapper)
    bm, refs = to_bileveljump(m)
    upper = _remap_bilevel(_objective_sign(m) * m.upper_objective, refs.variables)
    offset = JuMP.constant(upper)
    upper.constant = 0.0
    JuMP.set_objective(Upper(bm), MOI.MIN_SENSE, upper)
    return CompiledModel(Instance(MibSMaster(bm), nothing), Dict{VariableRef,VariableRef}(), offset)
end
