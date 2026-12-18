# Verified incumbents of the callback-based decomposition solvers (GBC, BVH).
#
# Gurobi accepts a master candidate for which the lazy constraint callback adds no cut. If the
# separation of a candidate does not finish (time limit), the solver adds no cut, stops the
# master and reports the best master solution whose subproblems were all separated.

"""
    _solution_key(master, value) -> key

Key of the master solution given by `value(var)`: the rounded linking (GBC) or leader (BVH)
variables, which determine the subproblem values.
"""
function _solution_key(master::Master, value)
    x_vals = Dict(a => value(master.link_vars[a]) for a in master.A)
    round_master_solution(x_vals)
    return key_master_sol(x_vals, master.A)
end

_solution_key(master::BVHMaster, value) = Tuple(value(x) > 0.5 for x in master.leader_vars)

function _record_subvalue!(mapping::Dict, msolkey, subname, value)
    per_sub = get!(mapping, msolkey) do
        Dict{String,Union{Nothing,Float64}}()
    end
    per_sub[subname] = value
    return nothing
end

"""
    _true_master_value(per_sub, sub_names, master_value, subobj_values)

Objective of a master solution with each `subObj` replaced by its subproblem's value; `nothing`
if a subproblem was not separated for this solution or is infeasible.
"""
function _true_master_value(per_sub, sub_names, master_value, subobj_values)
    isnothing(per_sub) && return nothing
    total = Float64(master_value)
    for n in sub_names
        v = get(per_sub, n, nothing)
        isnothing(v) && return nothing
        total += v - Float64(subobj_values[n])
    end
    return total
end

"""The record of the best separated master solution: its true objective and all master values."""
_new_verified_record(model::JuMP.Model) =
    Dict{Symbol,Any}(:value => Inf, :values => nothing, :objective => objective_function(model))

# Keep the best master solution whose subproblems were all separated: the solver reports it if
# the run ends with an incumbent that was not separated.
function _track_verified_solution!(cb_data, master::Union{Master,BVHMaster}, sub_names, subObj_val, msol_subvalue_mapping, msolkey, verified)
    isnothing(verified) && return nothing
    master_value = JuMP.value(v -> callback_value(cb_data, v), verified[:objective])
    true_value = _true_master_value(get(msol_subvalue_mapping, msolkey, nothing), sub_names, master_value, subObj_val)
    (isnothing(true_value) || true_value >= verified[:value]) && return nothing
    verified[:value] = true_value
    verified[:values] = Dict{VariableRef,Float64}(v => callback_value(cb_data, v) for v in all_variables(master.model))
    return nothing
end

"""
    _final_incumbent(master, subObj, sub_names, msol_subvalue_mapping, verified)

The solution reported when the master stopped without proving optimality. A master incumbent
is reported as is if all its subproblems were separated and their values equal `subObj`.
Otherwise the better one of the incumbent with its true value (if all its subproblems were
separated) and the best separated solution of the callback is reported. Returns
`(:master, value)`, `(:verified, value)` or `(:none, nothing)`.
"""
function _final_incumbent(master::Union{Master,BVHMaster}, subObj, sub_names, msol_subvalue_mapping, verified)
    master_true = nothing
    if primal_status(master.model) == MOI.FEASIBLE_POINT
        mobj = objective_value(master.model)
        msolkey = _solution_key(master, value)
        subobj_values = Dict(n => value(subObj[n]) for n in sub_names)
        master_true = _true_master_value(get(msol_subvalue_mapping, msolkey, nothing), sub_names, mobj, subobj_values)
        if !isnothing(master_true) && abs(master_true - mobj) <= 1e-6 * max(1.0, abs(mobj))
            return (:master, mobj)
        end
        per_sub = get(msol_subvalue_mapping, msolkey, nothing)
        missing_subs = isnothing(per_sub) ? length(sub_names) : count(n -> !haskey(per_sub, n), sub_names)
        @debug "The final master incumbent has objective $(mobj) and true value $(something(master_true, "unknown")); $(missing_subs) of $(length(sub_names)) subproblems were not separated for it."
    end
    if !isnothing(master_true) && master_true <= verified[:value]
        return (:master, master_true)
    elseif isfinite(verified[:value])
        return (:verified, verified[:value])
    end
    return (:none, nothing)
end

"""
Set the master's incumbent override from the solution chosen by `_final_incumbent` and the stat
`UnverifiedIncumbent` if it is not the master's incumbent. Returns the reported objective, or
`nothing` without a solution.
"""
function _report_incumbent!(master::Union{Master,BVHMaster}, subObj, sub_names, msol_subvalue_mapping, verified, param;
                            solver::AbstractString="GBC")
    kind, val = _final_incumbent(master, subObj, sub_names, msol_subvalue_mapping, verified)
    reported = primal_status(master.model) == MOI.FEASIBLE_POINT ? objective_value(master.model) : nothing
    if kind == :master && val == reported
        return val
    end
    param.stats.data["UnverifiedIncumbent"] = 1
    if kind == :none
        @info "$(solver) stopped with a master incumbent whose subproblems were not separated and has no separated solution to report."
        master.incumbent_override[] = Dict{VariableRef,Float64}()
        return nothing
    end
    @info "$(solver) stopped with a master incumbent whose subproblems were not separated; it reports $(kind == :master ? "the incumbent" : "the best separated solution") with objective $(val) instead of $(reported)."
    if kind == :verified
        master.incumbent_override[] = verified[:values]
    end
    return val
end

"""
Whether the master's optimum is proven: optimal termination and no timeout of the separation. After
a separation timeout, Gurobi may have accepted a candidate without its cuts and still report it
as optimal.
"""
_proven_optimal(model::JuMP.Model, stats) =
    termination_status(model) in (MOI.OPTIMAL, MOI.LOCALLY_SOLVED) &&
    get(stats.data, "Opt_status_override", nothing) ∉ ("Timeout", "Timeout_Submodel")

"""Value of master variable `x` in the reported solution (the incumbent override if set)."""
_reported_value(master::Union{Master,BVHMaster}, x::VariableRef) =
    isnothing(master.incumbent_override[]) ? value(x) : master.incumbent_override[][x]

"""Relative gap of the reported objective `opt` to the master bound."""
function _reported_relative_gap(model::JuMP.Model, opt)
    bound = objective_bound(model)
    iszero(opt) && return iszero(bound) ? 0.0 : Inf
    return abs(opt - bound) / abs(opt)
end
