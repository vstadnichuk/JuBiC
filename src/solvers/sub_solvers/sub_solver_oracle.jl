# A subsolver driven by user-provided optimization functions.
#
# Single-level subsolver. Every request JuBiC's GBC and BlC (user big-M) solvers
# send to a follower is a linear minimization over the follower's feasible set:
#
#     min  α · c(y) + β · r(y) + Σ_a k_a · y_a
#     s.t. y ∈ Y_f,   y_a = 0 for every resource a that is not available,
#
# where c is the follower objective, r is the follower's contribution to the
# leader objective, and y_a are the follower's linking variables:
#
#   - `solve_sub_for_x`                        : α = 1, β = 0, k = 0, available = x
#   - `compute_lower_bound_master_contribution`: α = 0, β = 1, k = 0, all available
#   - `separation!` (GBC Benders separation)   : α = g, β = 1, k = k, all available (optimality cuts)
#                                                 α = 0, β = 0, k = k, all available (feasibility cuts)
#
# Bilevel subsolver. The Benders-like separation (`separation_BlC!`, used by
# BlC with automatic big-M and by GBC with `bigMwithLC = true`) needs follower
# solutions that are *bilevel feasible*. Its function receives the same
# `FollowerQuery`, but chooses a set B of blocked resources (each costing k_a)
# and returns a follower response that is optimal for c given the remaining
# resources:
#
#     min  α · c(y) + β · r(y) + Σ_{a ∈ B} k_a
#     s.t. B ⊆ available resources,  y ∈ argmin { c(y') : y' ∈ Y_f, y'_a = 0 for a ∈ B or not available }
#
#   - `separation_BlC!`: α = -1, β = 0, k = k, all available
#
# The user guarantees that the returned y is optimal for the follower (bilevel
# feasible); JuBiC cannot verify this.

"""
    FollowerQuery

The request passed to a custom follower subsolver function (see `set_subsolver`
and `set_bilevel_subsolver`).

A **single-level** subsolver must return an optimal solution of

    min  follower_weight · c(y) + leader_weight · r(y) + Σ_a resource_costs[a] · y_a
    s.t. y feasible for the follower, and y_a = 0 whenever available[a] == false.

All weights are nonnegative in single-level queries. GBC's separation currently
sends `leader_weight` 1 (optimality cuts) or 0 (feasibility cuts, `follower_weight = 0`).

A **bilevel** subsolver chooses a set `B` of *blocked* resources among the
available ones and returns a follower response `y` that is optimal for the
follower objective `c` when only the available, non-blocked resources may be
used. It must minimize

    follower_weight · c(y) + leader_weight · r(y) + Σ_{a ∈ B} resource_costs[a]

over all such choices. Weights may be negative here: JuBiC calls it with
`follower_weight = -1`, i.e. it maximizes the follower cost minus blocking costs.

In both cases, `c` is the follower objective and `r` the follower's
contribution to the leader objective (both in minimization form).

# Fields
- `follower_weight::Float64`: weight α of the follower objective `c(y)`.
- `leader_weight::Float64`: weight β of the leader contribution `r(y)`.
- `resource_costs::Dict`: cost `k_a ≥ 0` for using (single-level) or blocking (bilevel) resource `a`.
- `available::Dict`: `available[a] == false` forbids using resource `a`.
- `time_limit::Float64`: seconds the function may use. Throw a `TimeoutException` if exceeded.
"""
struct FollowerQuery{T}
    follower_weight::Float64
    leader_weight::Float64
    resource_costs::Dict{T,Float64}
    available::Dict{T,Bool}
    time_limit::Float64
end

"""
    FollowerResponse(; feasible = true, used, blocked = [], follower_objective, leader_objective)
    FollowerResponse(feasible, used, follower_objective, leader_objective)
    infeasible_response()

The answer of a custom follower subsolver function to a `FollowerQuery`.

# Fields
- `feasible::Bool`: `false` if no follower solution exists for the query.
- `used::Dict`: value of the linking variable `y_a` (0 or 1) for every resource `a`.
- `blocked::Vector`: resources the bilevel subsolver blocked (ignored for single-level queries).
- `follower_objective::Float64`: `c(y)` of the returned solution.
- `leader_objective::Float64`: `r(y)` of the returned solution.
"""
struct FollowerResponse
    feasible::Bool
    used::Dict{Any,Float64}
    blocked::Vector{Any}
    follower_objective::Float64
    leader_objective::Float64
end

FollowerResponse(feasible::Bool, used::AbstractDict, follower_objective::Real, leader_objective::Real) =
    FollowerResponse(feasible, Dict{Any,Float64}(a => Float64(v) for (a, v) in pairs(used)), Any[], Float64(follower_objective), Float64(leader_objective))

function FollowerResponse(; feasible::Bool=true, used=Dict{Any,Float64}(), blocked=Any[], follower_objective::Real=0.0, leader_objective::Real=0.0)
    return FollowerResponse(
        feasible,
        Dict{Any,Float64}(a => Float64(v) for (a, v) in pairs(used)),
        collect(Any, blocked),
        Float64(follower_objective),
        Float64(leader_objective),
    )
end

"""
    infeasible_response()

Shorthand for a `FollowerResponse` stating that the query has no feasible solution.
"""
infeasible_response() = FollowerResponse(false, Dict{Any,Float64}(), Any[], 0.0, 0.0)

"""
    SubSolverOracle(name, A, oracle)
    SubSolverOracle(name, A, oracle, bilevel_oracle)

A `SubSolver` backed by user functions `f(q::FollowerQuery) -> FollowerResponse`:
`oracle` answers single-level queries, `bilevel_oracle` the bilevel
(Benders-like) separation. Either may be `nothing`, but not both. Without a
single-level function, follower responses for fixed leader decisions and the
lower bound are obtained from the bilevel function; GBC's separation then is
not available. Without a bilevel function, the subsolver is not bilevel capable.
See `FollowerQuery` for the problems the functions must solve.
"""
struct SubSolverOracle{T} <: SubSolver
    name::String
    A::Vector{T}
    oracle::Union{Nothing,Function}
    bilevel_oracle::Union{Nothing,Function}
    zero_leader_weight::Bool  # the single-level function answers queries with leader_weight = 0
    function SubSolverOracle{T}(name, A, oracle, bilevel_oracle, zero_leader_weight::Bool=true) where {T}
        isnothing(oracle) && isnothing(bilevel_oracle) &&
            throw(ArgumentError("SubSolverOracle $(name) needs a single-level or a bilevel subsolver function."))
        return new{T}(String(name), A, oracle, bilevel_oracle, zero_leader_weight)
    end
end

SubSolverOracle(name, A::Vector{T}, oracle, bilevel_oracle=nothing; zero_leader_weight::Bool=true) where {T} =
    SubSolverOracle{T}(name, A, oracle, bilevel_oracle, zero_leader_weight)

const _ORACLE_VALUE_TOLERANCE = 1e-3

"""Call the single-level function if available, otherwise the bilevel one (`kind = :single`), or the bilevel one (`kind = :bilevel`)."""
function _query_oracle(sol::SubSolverOracle{T}, follower_weight, leader_weight, kvals, available, time_limit; kind::Symbol=:single) where {T}
    use_bilevel = kind == :bilevel || isnothing(sol.oracle)
    f = use_bilevel ? sol.bilevel_oracle : sol.oracle
    label = use_bilevel ? "bilevel subsolver" : "custom subsolver"
    isnothing(f) && error("Follower $(sol.name) has no $(label) function.")

    costs = Dict{T,Float64}(a => Float64(get(kvals, a, 0.0)) for a in sol.A)
    avail = Dict{T,Bool}(a => Bool(get(available, a, true)) for a in sol.A)
    query = FollowerQuery{T}(Float64(follower_weight), Float64(leader_weight), costs, avail, Float64(time_limit))
    response = f(query)
    response isa FollowerResponse || throw(ArgumentError(
        "The $(label) of follower $(sol.name) must return a FollowerResponse, but returned $(typeof(response)).",
    ))
    response.feasible || return response
    blocked = Set(response.blocked)
    for a in blocked
        a in sol.A || throw(ArgumentError("The $(label) of follower $(sol.name) blocked the unknown resource $(repr(a))."))
    end
    for a in sol.A
        haskey(response.used, a) || throw(ArgumentError(
            "The $(label) of follower $(sol.name) did not report the value of resource $(repr(a)) in `used`.",
        ))
        used = response.used[a] > _ORACLE_VALUE_TOLERANCE
        if used && !avail[a]
            throw(ArgumentError(
                "The $(label) of follower $(sol.name) used resource $(repr(a)), although it was not available in the query.",
            ))
        elseif used && a in blocked
            throw(ArgumentError(
                "The $(label) of follower $(sol.name) used resource $(repr(a)), although it blocked it.",
            ))
        end
    end
    return response
end

_used_value(response::FollowerResponse, a) = response.used[a] > 0.5 ? 1.0 : 0.0

capacity_linking(::SubSolverOracle, a, params::SolverParam) = 1

function check(sol::SubSolverOracle, params::SolverParam)
    isempty(sol.A) && error("The custom subsolver of follower $(sol.name) has no linking resources.")
    return nothing
end

name(sol::SubSolverOracle) = sol.name

function compute_lower_bound_master_contribution(sol::SubSolverOracle, params::SolverParam, time_limit)
    response = _query_oracle(sol, 0.0, 1.0, Dict(), Dict(), time_limit)
    response.feasible || error("The custom subsolver of follower $(sol.name) reported that the follower problem is infeasible even with all resources available.")
    return response.leader_objective
end

supports_zero_leader_weight(sol::SubSolverOracle) = sol.zero_leader_weight && !isnothing(sol.oracle)

function separation!(sol::SubSolverOracle, sval, gvals, leader_weight, kvals::Dict, params::SolverParam, time_limit)
    isnothing(sol.oracle) && error("GBC separation of follower $(sol.name) needs a single-level subsolver function.")
    response = _query_oracle(sol, gvals, leader_weight, kvals, Dict(), time_limit)
    response.feasible || error("The custom subsolver of follower $(sol.name) reported an infeasible separation problem.")
    k_term = sum(Float64(get(kvals, a, 0.0)) * _used_value(response, a) for a in sol.A; init=0.0)
    opt_obj = gvals * response.follower_objective + leader_weight * response.leader_objective + k_term
    is_violate = !(sval < opt_obj + _ORACLE_VALUE_TOLERANCE)
    r = _round_integer_objective_if_close(response.leader_objective, params, sol.name, "leader value of the pricing solution")
    c = _round_integer_objective_if_close(response.follower_objective, params, sol.name, "follower value of the pricing solution")
    used = [a for a in sol.A if _used_value(response, a) > 0.5]
    return SubSolution(is_violate, r, c, opt_obj, used)
end

function separation_BlC!(sol::SubSolverOracle, sval, kvals::Dict, params::SolverParam, time_limit)
    isnothing(sol.bilevel_oracle) && error(
        "Follower $(sol.name) has no bilevel subsolver, which BlC with automatic big-M and GBC with bigMwithLC need. Set one with set_bilevel_subsolver.",
    )
    response = _query_oracle(sol, -1.0, 0.0, kvals, Dict(), time_limit; kind=:bilevel)
    response.feasible || error("The bilevel subsolver of follower $(sol.name) reported an infeasible separation problem.")
    blocked = [a for a in sol.A if a in Set(response.blocked)]
    k_term = sum(Float64(get(kvals, a, 0.0)) for a in blocked; init=0.0)
    opt_obj = response.follower_objective - k_term
    is_violate = !(sval > opt_obj - _ORACLE_VALUE_TOLERANCE)
    r = _round_integer_objective_if_close(response.leader_objective, params, sol.name, "leader value of the BlC separation solution")
    c = _round_integer_objective_if_close(response.follower_objective, params, sol.name, "follower value of the BlC separation solution")
    # For Benders-like cuts, the relevant resources are the ones the follower may NOT use.
    return SubSolution(is_violate, r, c, opt_obj, blocked)
end

supports_bilevel_subproblem_solver(sol::SubSolverOracle) = !isnothing(sol.bilevel_oracle)

set_nthreads(::SubSolverOracle, n) = nothing
set_singlethread(::SubSolverOracle) = nothing

function solve_sub_for_x(sol::SubSolverOracle, xvals, params::SolverParam, time_limit)
    available = Dict(a => round(xvals[a]) > 0.5 for a in sol.A)
    response = _query_oracle(sol, 1.0, 0.0, Dict(), available, time_limit)
    response.feasible || return false, 0, 0, Dict()
    y_vals = Dict(a => _used_value(response, a) for a in sol.A)
    return true, response.follower_objective, response.leader_objective, y_vals
end
