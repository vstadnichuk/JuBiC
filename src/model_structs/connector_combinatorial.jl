############ ConnectorCombinatorial ############

"""
    ConnectorCombinatorial{T}

The connector LP of one follower, solved without an LP solver. For a master solution x̄
with closed resources `B = {a : x̄_a = 0}`, a dual point `(s, k, g)` with `k = 0` on the
open resources is optimal for the connector LP if and only if

- `s = θ + c̄ g`, where `θ` is the leader value of a follower solution that uses only open
  resources and has follower value `c̄`, and
- `Σ_{a ∈ y ∩ B} k_a ≥ s - r(y) - g c(y)` for all follower solutions `y` (a covering
  problem in `k`).

The connector computes `θ` and the smallest valid `g` in closed form from the pool of
follower solutions, covers the pool rows with a ratio greedy (optionally followed by a
minimality pass), and checks the point with one call of `separation!`. A violated follower
solution is added to the pool, and the steps are repeated. Feasibility cuts are the case
`s = 1`, `g = 0` with leader weight 0.

`lp` is an empty model; it is kept so that the shared setup of the connector models (worker
environments) applies unchanged.
"""
struct ConnectorCombinatorial{T} <: AbstractConnectorLP{T}
    lp::Model
    A::Vector{T}
    link_vars::Dict{T,VariableRef}
    sub_solver::SubSolver
    lower_bound_obj_contribution::Number
    blc_cut_generator::Union{ConnectorLP_BlC,Nothing}
    my_subsolutions::AbstractVector{ConSubsolCut}
    g_round_digits::Int
    incremental::Bool  # keep the cover between rounds while s and g are unchanged (`combinatorial_cover = :incremental`)
    numeric_state::Dict{Symbol,Any}
end

function ConnectorCombinatorial(lp::Model, A::Vector{T}, link_vars::Dict{T,VariableRef}, sub_solver::SubSolver,
                                lower_bound, blc_cut_generator, g_round_digits::Int, incremental::Bool=true) where T
    return ConnectorCombinatorial{T}(lp, A, link_vars, sub_solver, lower_bound, blc_cut_generator,
        Vector{ConSubsolCut}(), g_round_digits, incremental, Dict{Symbol,Any}())
end

# resources with x̂_a = 0 (x̂_a = capacity · x̄_a is rounded to an integer in genBenders_cut!)
_closed_resources(C::ConnectorCombinatorial, xcoef) = Set(a for a in C.A if Float64(xcoef[a]) < 0.5)

function _prepare_optimality!(C::ConnectorCombinatorial, xcoef, optL2, optL2_risk, params::GBCparam)
    C.numeric_state[:mode] = :optimality
    C.numeric_state[:cbar] = Float64(optL2)
    C.numeric_state[:closed] = _closed_resources(C, xcoef)
    C.numeric_state[:minimal] = _pareto_optimality_requested(params)
    return nothing
end

_needs_pareto_phase(::ConnectorCombinatorial) = false

function _prepare_feasibility!(C::ConnectorCombinatorial, xcoef, params::GBCparam; homogeneous::Bool)
    C.numeric_state[:mode] = :feasibility
    C.numeric_state[:closed] = _closed_resources(C, xcoef)
    C.numeric_state[:minimal] = false
    return nothing
end

function _check_feasibility_certificate(C::ConnectorCombinatorial)
    point = _current_point(C)
    any(v > 0 for v in values(point[:k])) || throw(NumericalIssueException(
        "The follower of connector $(C) is infeasible for the master solution, but the combinatorial connector found no closed resource to cover.",
        "Terminate_Numerics",
    ))
    return nothing
end

_finish_connector_solve!(::ConnectorCombinatorial) = nothing

function _add_subsolution!(C::ConnectorCombinatorial, csc::ConSubsolCut)
    push!(C.my_subsolutions, csc)
    return csc
end

function _clear_pool!(C::ConnectorCombinatorial)
    empty!(C.my_subsolutions)
    return nothing
end

function _store_point!(C::ConnectorCombinatorial)
    throw(NumericalIssueException(
        "The combinatorial connector $(C) has no connector point; it is set by iterate_subsolver.",
        "Terminate_Numerics",
    ))
end

_write_connector_to_file(::ConnectorCombinatorial, path) = nothing

function _set_point!(C::ConnectorCombinatorial, s, g, k)
    C.numeric_state[:point] = Dict{Symbol,Any}(:s => Float64(s), :g => Float64(g), :k => k)
    return nothing
end

"""
    _combinatorial_master(C)

`θ`, `g` and `s = θ + c̄ g` from the pool: `θ` is the smallest leader value of the pool
solutions that use only open resources and attain the follower optimum `c̄`; `g` is the
smallest value with `θ + c̄ g ≤ r_p + c_p g` for all other pool solutions `p` that use only
open resources.
"""
function _combinatorial_master(C::ConnectorCombinatorial)
    cbar = C.numeric_state[:cbar]
    closed = C.numeric_state[:closed]
    open_solutions = [p for p in C.my_subsolutions if !any(a in closed for a in p.res)]
    # solutions with c_p ≤ c̄ attain the follower optimum (c_p < c̄ only up to the follower's gap)
    tied(p) = Float64(p.objL2) <= cbar || _same_objective_value(p.objL2, cbar)
    attaining = [p for p in open_solutions if tied(p)]
    isempty(attaining) && throw(NumericalIssueException(
        "The combinatorial connector $(C) has no pool solution with only open resources and follower value c̄=$(cbar).",
        "Terminate_Numerics",
    ))
    theta = minimum(Float64(p.objL1) for p in attaining)
    g = 0.0
    for p in open_solutions
        tied(p) && continue
        g = max(g, (theta - Float64(p.objL1)) / (Float64(p.objL2) - cbar))
    end
    C.numeric_state[:theta] = theta
    return theta + cbar * g, g
end

"""
    _combinatorial_cover(C, s, g, leader_weight, minimal; start=nothing)

Cover the pool rows `Σ_{a ∈ p ∩ B} k_a ≥ d_p = s - leader_weight · r_p - g c_p`.

- `start = nothing`: ratio greedy from `k = 0` (`_greedy_cover!`).
- `start = (k = ..., picks = ...)`: the cover of the previous round with the same `s` and `g`.
  Each row it leaves uncovered is covered by raising its resource that lies in the most pool rows.

With `minimal`, lower each picked `k_a` in reverse pick order as far as all rows stay covered
(componentwise minimal on the pool). Returns `k` on all resources (zero on open ones) and
stores the pick order in `numeric_state[:cover_picks]`.
"""
function _combinatorial_cover(C::ConnectorCombinatorial{T}, s, g, leader_weight, minimal::Bool; start=nothing) where T
    closed = C.numeric_state[:closed]
    closed_list = [a for a in C.A if a in closed]
    index = Dict(a => i for (i, a) in enumerate(closed_list))
    tol = 1e-9 * max(1.0, abs(Float64(s)))

    rows = Vector{Vector{Int}}()
    needs = Float64[]
    for p in C.my_subsolutions
        need = Float64(s) - Float64(leader_weight) * Float64(p.objL1) - Float64(g) * Float64(p.objL2)
        need <= tol && continue
        row = unique([index[a] for a in p.res if haskey(index, a)])
        isempty(row) && throw(NumericalIssueException(
            "The combinatorial connector $(C) cannot cover the follower solution $(p): it uses no closed resource but needs $(need).",
            "Terminate_Numerics",
        ))
        push!(rows, row)
        push!(needs, need)
    end

    kc = zeros(length(closed_list))
    rows_of = [Int[] for _ in closed_list]
    for (r, row) in enumerate(rows), i in row
        push!(rows_of[i], r)
    end
    picks = Int[]
    if isnothing(start)
        _greedy_cover!(kc, picks, rows, rows_of, needs, tol)
    else
        # keep the previous cover; cover each row that is not covered by it (usually the new one)
        # with the resource of the row that lies in the most pool rows
        for (a, v) in start.k
            i = get(index, a, 0)
            i > 0 && (kc[i] = v)
        end
        append!(picks, (index[a] for a in start.picks if haskey(index, a)))
        for (r, row) in enumerate(rows)
            residual = needs[r] - sum(kc[i] for i in row)
            residual > tol || continue
            best = row[argmax([length(rows_of[i]) for i in row])]
            kc[best] += residual
            push!(picks, best)
        end
    end

    if minimal
        coverage = [sum(kc[i] for i in row) for row in rows]
        for i in unique(reverse(picks))
            slack = minimum((coverage[r] - needs[r] for r in rows_of[i]); init=Inf)
            lower = min(kc[i], max(0.0, slack))
            lower > 0 || continue
            kc[i] -= lower
            for r in rows_of[i]
                coverage[r] -= lower
            end
        end
    end

    C.numeric_state[:cover_picks] = [closed_list[i] for i in picks]
    k = Dict{T,Float64}(a => 0.0 for a in C.A)
    for (i, a) in enumerate(closed_list)
        k[a] = kc[i]
    end
    return k
end

# Ratio greedy from k = 0: pick the closed resource in the most uncovered rows (ties: larger
# residual sum) and raise it by the smallest residual need of these rows. Per resource, the
# number of uncovered rows and their residual sum are kept up to date.
function _greedy_cover!(kc, picks, rows, rows_of, needs, tol)
    residual = copy(needs)
    count = [length(rows_of[i]) for i in eachindex(kc)]
    ressum = [sum((residual[r] for r in rows_of[i]); init=0.0) for i in eachindex(kc)]
    uncovered = length(rows)
    while uncovered > 0
        # most uncovered rows per unit of weight (all weights are 1); ties: larger residual
        best, best_count, best_res = 0, 0, -Inf
        for i in eachindex(kc)
            if count[i] > best_count || (count[i] == best_count && count[i] > 0 && ressum[i] > best_res)
                best, best_count, best_res = i, count[i], ressum[i]
            end
        end
        delta = minimum(residual[r] for r in rows_of[best] if residual[r] > tol)
        kc[best] += delta
        push!(picks, best)
        for r in rows_of[best]
            residual[r] > tol || continue
            residual[r] -= delta
            covered = residual[r] <= tol
            covered && (uncovered -= 1)
            for j in rows[r]
                ressum[j] -= covered ? residual[r] + delta : delta
                covered && (count[j] -= 1)
            end
        end
    end
    return kc
end

"""
    iterate_subsolver(C::ConnectorCombinatorial, params, time_limit; phase, leader_weight)

Compute the connector point of the combinatorial connector: master in closed form and
greedy cover on the pool, then one `separation!` call; repeat while it finds a violated
follower solution. With `C.incremental`, a round whose `s` and `g` equal those of the previous
round starts from the previous cover. Without pricing at leader weight 0, a feasibility cut uses `k = 1` on all
closed resources, which is valid because every follower solution uses one of them.
"""
function iterate_subsolver(C::ConnectorCombinatorial, params::GBCparam, time_limit;
                           phase::AbstractString="standard", leader_weight::Float64=1.0)
    start_time = time()
    deadline = start_time + max(0.0, Float64(time_limit))
    deadline <= time() && throw(TimeoutException("We reached the time limit before solving the combinatorial connector $(name(C))."))
    if !haskey(params.stats.data, "ConnectorLPIterations")
        new_stat!(params.stats, "ConnectorLPIterations", 0)
    end
    _ensure_connector_time_stats!(params.stats)

    feasibility = C.numeric_state[:mode] == :feasibility
    closed = C.numeric_state[:closed]
    minimal = C.numeric_state[:minimal]

    if feasibility && !iszero(leader_weight)
        isempty(closed) && throw(NumericalIssueException(
            "The follower of connector $(C) is infeasible for the master solution, but no resource is closed.",
            "Terminate_Numerics",
        ))
        _set_point!(C, 1.0, 0.0, Dict(a => (a in closed ? 1.0 : 0.0) for a in C.A))
        return time() - start_time
    end

    previous = nothing  # (s, g, k, picks) of the previous round, for the incremental cover
    while true
        add_stat!(params.stats, "ConnectorLPIterations", 1)
        C.numeric_state[:connector_phase] = "$(phase)_combinatorial_master"
        master_time = @elapsed begin
            s, g = feasibility ? (1.0, 0.0) : _combinatorial_master(C)
            start = C.incremental && !isnothing(previous) && previous.s == s && previous.g == g ?
                (k=previous.k, picks=previous.picks) : nothing
            k = _combinatorial_cover(C, s, g, feasibility ? 0.0 : leader_weight, minimal; start)
            _set_point!(C, s, g, k)
            previous = (s=s, g=g, k=k, picks=C.numeric_state[:cover_picks])
        end
        _add_connector_time!(params.stats, "ConnectorLPTimeLP", master_time)
        @debug "The combinatorial connector point is s=$(s), g=$(g), and non-zero k=$(Dict(a => v for (a, v) in k if v != 0))."

        C.numeric_state[:connector_phase] = "$(phase)_pricing"
        remaining_time = deadline - time()
        remaining_time <= 0 && throw(TimeoutException("We reached the time limit before pricing the combinatorial connector $(name(C))."))
        local sol
        pricing_time = @elapsed begin
            sol = separation!(C.sub_solver, s, g, leader_weight, k, params, remaining_time)
        end
        _add_connector_time!(params.stats, "ConnectorLPTimePricing", pricing_time)
        sol.vio || return time() - start_time

        csc = ConSubsolCut(sol.A_sub, sol.obj_second_level, sol.obj_first_level)
        if csc in C.my_subsolutions
            err = _duplicate_connector_cut_error(C, csc, s, sol.obj_compare, 10e-4)
            @error err.message
            throw(err)
        end
        if feasibility && !any(a in closed for a in csc.res)
            throw(NumericalIssueException(
                "The follower of connector $(C) is infeasible for the master solution, but pricing found the follower solution $(csc) with only open resources.",
                "Terminate_Numerics",
            ))
        end
        _add_subsolution!(C, csc)
        @debug "Combinatorial connector $(name(C)) adds the follower solution $(csc) to its pool."
        deadline < time() && throw(TimeoutException("We reached the time limit when solving the combinatorial connector $(name(C))."))
    end
end
