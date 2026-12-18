# Solving a JuBiCModel and querying results.

"""
    JuBiCResult

Outcome of `optimize!` on a `JuBiCModel`.

# Fields
- `solver::String`: name of the solver that ran (or was rejected).
- `status::MOI.TerminationStatusCode`: termination status (`INVALID_MODEL` if the
  compatibility check failed; then nothing was solved).
- `objective_value::Union{Nothing,Float64}`: objective in the user's sense.
- `leader_values::Dict{VariableRef,Float64}`: values of the user's leader variables.
- `compatibility::Union{Nothing,CompatibilityReport}`
- `stats::RunStats`: the raw statistics of the Core/AddOn solver.
- `output_folder::Union{Nothing,String}`
- `error::Union{Nothing,String}`: message if compilation or the solver threw.
"""
mutable struct JuBiCResult
    solver::String
    status::MOI.TerminationStatusCode
    objective_value::Union{Nothing,Float64}
    leader_values::Dict{VariableRef,Float64}
    compatibility::Union{Nothing,CompatibilityReport}
    stats::RunStats
    output_folder::Union{Nothing,String}
    error::Union{Nothing,String}
    follower_values::Dict{String,Dict{VariableRef,Float64}}
end

JuBiCResult(solver, status, objective, leader_values, compatibility, stats, folder, error) =
    JuBiCResult(solver, status, objective, leader_values, compatibility, stats, folder, error, Dict{String,Dict{VariableRef,Float64}}())

_output_folder(o::OutputOptions) = isnothing(o.folder) ? mktempdir(; prefix="jubic_") : (mkpath(o.folder); o.folder)

function _new_stats(o::OutputOptions)
    stats = RunStats()
    stats.data["enable_output_logs"] = o.write_logs
    return stats
end

function _params(s::GBC, wrapper, folder, stats)
    return GBCparam(
        wrapper, s.output.debug, folder, s.output.format, stats,
        s.time_limit, s.seed, s.threads_master, s.threads_sub, s.parallel_separation,
        s.pareto, s.warmstart, s.big_m_with_lc, s.trim_coeff, s.infinity, s.connector_s_bound,
        s.g_round_digit, s.integer_objective, s.pareto_band_tolerance, s.blc_pareto_band_tolerance,
        s.parallel_subsolvers, _check_connector_kind(s.connector), _check_combinatorial_cover(s.combinatorial_cover),
    )
end

function _params(s::BlC, wrapper, folder, stats, mode::Symbol)
    if mode == :user
        return BLCparam(
            wrapper, s.output.debug, folder, s.output.format, stats,
            s.time_limit, s.seed, s.threads_master, s.threads_sub, s.parallel_separation,
            s.integer_objective, s.parallel_subsolvers,
        )
    end
    return BlCLagparam(
        wrapper, s.output.debug, folder, s.output.format, stats,
        s.time_limit, s.seed, s.threads_master, s.threads_sub, s.parallel_separation,
        s.pareto, s.warmstart, s.infinity, s.blc_pareto_band_tolerance, s.parallel_subsolvers,
    )
end

_params(s::MibS, wrapper, folder, stats) = MibSparam(s.output.debug, folder, stats, Float64(s.time_limit))

_params(s::BVH, wrapper, folder, stats) = BVHparam(
    wrapper, s.output.debug, folder, s.output.format, stats, s.time_limit, s.seed,
    s.threads_master, s.threads_sub, s.parallel_separation, s.parallel_subsolvers, s.partial_decomposition,
    _check_bvh_pareto(s.pareto))

_params(s::StrongDuality, wrapper, folder, stats) =
    MIPparam(wrapper, s.output.debug, folder, s.output.format, stats, s.time_limit, s.seed, s.threads)

_solver_params(s::BlC, wrapper, folder, stats, report) = _params(s, wrapper, folder, stats, report.decisions[:blc_mode])
_solver_params(s, wrapper, folder, stats, report) = _params(s, wrapper, folder, stats)

# A model without followers is solved as its leader MIP, with the solver's MIP
# wrapper, time limit, and output settings.
_single_level_threads(s) = hasfield(typeof(s), :threads) ? s.threads :
                            hasfield(typeof(s), :threads_master) ? s.threads_master : 8
_single_level_params(s, wrapper, folder, stats) = MIPparam(
    wrapper, _output(s).debug, folder, _output(s).format, stats, Float64(s.time_limit),
    hasfield(typeof(s), :seed) ? s.seed : 42, _single_level_threads(s))

function _compile_or_single_level(m::JuBiCModel, s, report, wrapper, folder, stats)
    if isempty(m.followers)
        leader, leader_map = _copy_leader(m, () -> get_next_optimizer(wrapper))
        return CompiledModel(Instance(MIPMaster(leader), nothing), leader_map, 0.0), _single_level_params(s, wrapper, folder, stats)
    end
    return compile_model(m, s, report, wrapper), _solver_params(s, wrapper, folder, stats, report)
end

function _master_model(instance::Instance)
    master = instance.master
    master isa Master && return master.model
    master isa BlCMaster && return master.hpr
    master isa BlCLagMaster && return master.model
    master isa MIPMaster && return master.mymip
    master isa BVHMaster && return master.model
    return nothing
end

function _read_leader_values(compiled::CompiledModel)
    values = Dict{VariableRef,Float64}()
    model = _master_model(compiled.instance)
    (isnothing(model) || isempty(compiled.leader_map)) && return values
    master = compiled.instance.master
    if master isa Union{Master,BVHMaster} && !isnothing(master.incumbent_override[])
        override = master.incumbent_override[]
        isempty(override) && return values
        for (user_var, compiled_var) in compiled.leader_map
            values[user_var] = override[compiled_var]
        end
        return values
    end
    try
        primal_status(model) == MOI.FEASIBLE_POINT || return values
        for (user_var, compiled_var) in compiled.leader_map
            values[user_var] = JuMP.value(compiled_var)
        end
    catch err
        @debug "Could not read leader values: $(sprint(showerror, err))"
        empty!(values)
    end
    return values
end

"""
    optimize!(model::JuBiCModel)
    optimize!(model::JuBiCModel, solver::AbstractJuBiCSolver)

Check the model's structural compatibility with the solver (default: the
solver set with `set_solver`, otherwise `GBC()`), compile it, and solve it.
Never throws for structural or solver problems: inspect
`termination_status(model)` and `compatibility_report(model)`.
"""
JuMP.optimize!(m::JuBiCModel) = JuMP.optimize!(m, selected_solver(m))

function JuMP.optimize!(m::JuBiCModel, s::AbstractJuBiCSolver)
    report = check_compatibility(m, s)
    for issue in warnings(report)
        @warn "$(solver_name(s)): $(issue.message)"
    end
    if !is_compatible(report)
        @warn "The model is incompatible with solver $(solver_name(s)); nothing was solved. See compatibility_report(model)." report
        m.result = JuBiCResult(solver_name(s), MOI.INVALID_MODEL, nothing, Dict{VariableRef,Float64}(), report, RunStats(), nothing, nothing)
        return m.result
    end

    wrapper = _mip_wrapper(s)
    folder = _output_folder(_output(s))
    stats = _new_stats(_output(s))
    compiled = nothing
    try
        compiled, params = _compile_or_single_level(m, s, report, wrapper, folder, stats)
        solve_instance!(compiled.instance, params)
    catch err
        @error "Solver $(solver_name(s)) failed: $(sprint(showerror, err))"
        m.result = JuBiCResult(solver_name(s), MOI.OTHER_ERROR, nothing, Dict{VariableRef,Float64}(), report, stats, folder, sprint(showerror, err))
        return m.result
    end

    status = JuMP.termination_status(stats)
    objective = nothing
    if haskey(stats.data, "Opt") && has_solution(status)
        objective = _objective_sign(m) * (Float64(stats.data["Opt"]) + compiled.objective_offset)
    end
    solver_error = haskey(stats.data, "Error") ? string(stats.data["Error"]) : nothing   # caught by the solver itself
    m.result = JuBiCResult(solver_name(s), status, objective, _read_leader_values(compiled), report, stats, folder, solver_error)
    return m.result
end

############ Result queries ############

function _result(m::JuBiCModel)
    isnothing(m.result) && throw(ArgumentError("The model has not been solved yet. Call optimize!(model) first."))
    return m.result
end

"""Return the `JuBiCResult` of the last `optimize!` call."""
result(m::JuBiCModel) = _result(m)

"""
MathOptInterface termination status of the last solve: `OPTIMIZE_NOT_CALLED`
before the first solve, `INVALID_MODEL` if the model is incompatible with the
solver, and `OTHER_ERROR` if the solver failed.
"""
JuMP.termination_status(m::JuBiCModel) = isnothing(m.result) ? MOI.OPTIMIZE_NOT_CALLED : m.result.status

"""Compatibility report of the last solve."""
compatibility_report(m::JuBiCModel) = _result(m).compatibility

"""Raw statistics (`RunStats`) of the last solve."""
solver_statistics(m::JuBiCModel) = _result(m).stats

"""Whether the last solve produced a leader solution that `value` can return."""
JuMP.has_values(m::JuBiCModel) = !isnothing(m.result) && !isempty(m.result.leader_values)

function JuMP.objective_value(m::JuBiCModel)
    r = _result(m)
    isnothing(r.objective_value) && throw(ArgumentError("No objective value available (status $(r.status))."))
    return r.objective_value
end

function JuMP.solve_time(m::JuBiCModel)
    stats = _result(m).stats.data
    return Float64(get(stats, "runtime", NaN))
end

"""
    value(model::JuBiCModel, x)

Value of a variable (or a container of variables) in the last solution.
Leader values come from the solver. Follower values are computed by solving
the follower problem for the leader solution (optimistic: among the
follower-optimal solutions, the best one for the leader).
"""
function JuMP.value(m::JuBiCModel, var::VariableRef)
    r = _result(m)
    label = _owner_label(m, var)
    if label === :leader
        haskey(r.leader_values, var) || throw(ArgumentError(
            "No value for leader variable $(var) is available (status $(r.status), solver $(r.solver)).",
        ))
        return r.leader_values[var]
    elseif label isa FollowerData
        return _follower_values(m, label)[var]
    end
    throw(ArgumentError("Variable $(var) does not belong to this model."))
end

JuMP.value(m::JuBiCModel, vars::AbstractArray{VariableRef}) = map(v -> JuMP.value(m, v), vars)
JuMP.value(m::JuBiCModel, expr::GenericAffExpr) =
    JuMP.constant(expr) + sum((coef * JuMP.value(m, var) for (var, coef) in expr.terms); init=0.0)

"""Value of leader variable `x` in the last solution, rounded if `x` is integer."""
function _leader_value(r, x::VariableRef)
    haskey(r.leader_values, x) || throw(ArgumentError(
        "Follower values need the leader solution, which is not available (status $(r.status), solver $(r.solver)).",
    ))
    v = r.leader_values[x]
    return is_binary(x) || is_integer(x) ? round(v) : v
end

"""`func` with the leader variables fixed to their values and the follower variables mapped by `vmap`."""
function _fix_leader(m::JuBiCModel, r, func::AffExpr, vmap)
    fixed = AffExpr(JuMP.constant(func))
    for (v, coef) in func.terms
        _owner_label(m, v) === :leader ? add_to_expression!(fixed, coef * _leader_value(r, v)) :
                                         add_to_expression!(fixed, coef, vmap[v])
    end
    return fixed
end

"""Add the linking constraints of follower `f` to `target`, with the leader decision fixed."""
function _add_fixed_linking!(target, m::JuBiCModel, r, f::FollowerData, vmap)
    for a in f.resources
        y, x = f.links[a]
        @constraint(target, vmap[y] <= _leader_value(r, x))
    end
    for (_, func, sense) in f.general_links
        _add_sense_constraint!(target, _fix_leader(m, r, func, vmap), sense)
    end
end

function _check_follower_values_available(f::FollowerData)
    isnothing(f.subsolver) || throw(ArgumentError(
        "Follower $(f.name) uses a custom subsolver; its variable values are not available.",
    ))
    _follower_has_model(f) || throw(ArgumentError("Follower $(f.name) has no variables."))
end

"""Optimal value of follower `f` for the leader solution of the last solve, and a copy of its model with the leader decision fixed."""
function _follower_optimum(m::JuBiCModel, r, f::FollowerData, optimizer)
    fm, refmap = copy_model(f.model)
    set_optimizer(fm, optimizer)
    set_silent(fm)
    _add_fixed_linking!(fm, m, r, f, refmap)
    c = _remap(_follower_objective(f), refmap)
    @objective(fm, Min, c)
    optimize!(fm)
    termination_status(fm) == MOI.OPTIMAL || throw(ArgumentError(
        "The follower problem of $(f.name) could not be solved for the leader solution (status $(termination_status(fm))).",
    ))
    return objective_value(fm), fm, refmap, c
end

_optimality_tolerance(best_c) = 1e-6 * max(1.0, abs(best_c))

"""Optimistic follower response to the leader solution of the last solve."""
function _follower_values(m::JuBiCModel, f::FollowerData)
    r = _result(m)
    cache = r.follower_values
    haskey(cache, f.name) && return cache[f.name]
    isempty(m.couplings) || return _coupled_follower_values!(m)[f.name]
    _check_follower_values_available(f)

    wrapper = GurobiSolver()
    best_c, fm, refmap, c = _follower_optimum(m, r, f, () -> get_next_optimizer(wrapper))
    _, r_terms = _split_upper_objective(m)
    @constraint(fm, c <= best_c + _optimality_tolerance(best_c))
    @objective(fm, Min, _remap(r_terms[f.name], refmap))
    optimize!(fm)
    termination_status(fm) == MOI.OPTIMAL || throw(ArgumentError(
        "The optimistic follower response of $(f.name) could not be computed (status $(termination_status(fm))).",
    ))
    values = Dict{VariableRef,Float64}(var => JuMP.value(refmap[var]) for var in all_variables(f.model))
    cache[f.name] = values
    return values
end

"""
Optimistic responses of all followers at once, for models with coupling
constraints: among the follower-optimal solutions, the best one for the leader
that satisfies the coupling constraints.
"""
function _coupled_follower_values!(m::JuBiCModel)
    r = _result(m)
    foreach(_check_follower_values_available, m.followers)
    wrapper = GurobiSolver()
    optimizer = () -> get_next_optimizer(wrapper)
    joint = JuMP.Model(optimizer)
    set_silent(joint)
    _, r_terms = _split_upper_objective(m)
    leader_obj = AffExpr(0.0)
    vmaps = Dict{String,Any}()
    for f in m.followers
        best_c, _, _, _ = _follower_optimum(m, r, f, optimizer)
        vmap = _copy_block!(joint, f.model; relax=false, prefix="$(f.name)_")
        _add_fixed_linking!(joint, m, r, f, vmap)
        @constraint(joint, _remap(_follower_objective(f), vmap) <= best_c + _optimality_tolerance(best_c))
        add_to_expression!(leader_obj, _remap(r_terms[f.name], vmap))
        vmaps[f.name] = vmap
    end
    all_vars = merge(values(vmaps)...)
    for (_, func, sense) in m.couplings
        _add_sense_constraint!(joint, _fix_leader(m, r, func, all_vars), sense)
    end
    @objective(joint, Min, leader_obj)
    optimize!(joint)
    termination_status(joint) == MOI.OPTIMAL || throw(ArgumentError(
        "The optimistic follower responses satisfying the coupling constraints could not be computed (status $(termination_status(joint))).",
    ))
    for f in m.followers
        r.follower_values[f.name] = Dict{VariableRef,Float64}(var => JuMP.value(vmaps[f.name][var]) for var in all_variables(f.model))
    end
    return r.follower_values
end
