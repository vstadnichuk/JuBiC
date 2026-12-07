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

"""Copy of a follower model with objective `min c`, plus its y variables, r and c."""
function _copy_follower(f::FollowerData, r::AffExpr, optimizer)
    fm, refmap = copy_model(f.model)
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
            push!(subs, SubSolverOracle(f.name, _narrow(f.resources), single, f.bilevel_subsolver))
        elseif isnothing(f.subsolver)
            fm, fA, y, r, c = _copy_follower(f, r_terms[f.name], optimizer)
            push!(subs, SubSolverJuMP(f.name, fm, fA, y, r, c))
        else
            push!(subs, SubSolverOracle(f.name, _narrow(f.resources), f.subsolver))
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

"""Build the high-point relaxation: leader + all follower blocks with linking."""
function _build_hpr(m::JuBiCModel, optimizer)
    hpr, leader_map = _copy_leader(m, optimizer)
    A, link = _resources_and_links(m, leader_map)
    _, r_terms = _split_upper_objective(m)
    leader_obj = objective_function(hpr)
    c_terms = Dict{String,AffExpr}()
    for f in m.followers
        vmap = _copy_block!(hpr, f.model; relax=false, prefix="hpr_$(f.name)_")
        for a in f.resources
            @constraint(hpr, vmap[f.links[a][1]] <= link[a])
        end
        add_to_expression!(leader_obj, _remap(r_terms[f.name], vmap))
        c_terms[f.name] = _remap(_follower_objective(f), vmap)
    end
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
                push!(subs, SubSolverOracle(f.name, A, _pad_oracle(f.subsolver, own(f))))
            end
        end
        master = BlCMaster(hpr, A, link, _master_big_m(m), names, c_terms)
    else
        for f in m.followers
            choice = report.decisions[Symbol("bilevel_subsolver_", f.name)]
            if choice == :custom
                push!(subs, SubSolverOracle(f.name, A, _pad_oracle(f.subsolver, own(f)), _pad_oracle(f.bilevel_subsolver, own(f))))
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
    vmap = Dict{VariableRef,Any}()
    for var in all_variables(f.model)
        vmap[var] = _create_variable!(Lower(bm), var)
    end
    _add_constraints!(Lower(bm), f.model, vmap)
    remap(expr) = JuMP.constant(expr) + sum((coef * vmap[var] for (var, coef) in expr.terms); init=0.0)
    r_bm = remap(r)
    c_bm = remap(_follower_objective(f))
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
    for f in m.followers
        fm, fA, y, r, c = _copy_follower(f, r_terms[f.name], optimizer)
        relax_integrality(fm)   # exact only if the follower's LP relaxation is integral
        push!(subs, SubSolverJuMP(f.name, fm, fA, y, r, c))
    end
    big_m_by_follower = Dict{String,Any}(f.name => _big_m_function(m, f) for f in m.followers)
    big_m = (a, follower) -> big_m_by_follower[follower](a)
    instance = build_strong_duality_mip_instance(leader, link, subs, big_m;
        product_mode=s.product, copy_master=false, verbose=false)
    return CompiledModel(instance, leader_map, 0.0)
end

function compile(m::JuBiCModel, s::MibS, report::CompatibilityReport, wrapper::SolverWrapper)
    # Reuse the GBC compilation without partial decomposition and transform it.
    gbc = compile(m, GBC(partial_decomposition=false), report, wrapper)
    leader_obj, _ = _split_upper_objective(m)
    _, r_terms = _split_upper_objective(m)
    # MibS ignores objective constants, so they are added back afterwards.
    offset = JuMP.constant(leader_obj) + sum(JuMP.constant(r) for r in values(r_terms); init=0.0)
    instance = transform_GBC_to_MibS(gbc.instance, wrapper)
    return CompiledModel(instance, Dict{VariableRef,VariableRef}(), offset)
end
