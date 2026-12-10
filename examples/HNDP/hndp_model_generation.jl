# Path enumeration and big-M rules of the network design models in
# hndp_interface.jl and hndp_path_model.jl.
using JuBiC
using JuMP
using Graphs
using Gurobi

include("hndp_network_generation.jl")
include("hndp_astar_wrapper.jl")

const HNDP_BIGM_FIXED_NETWORK_PATH = :fixed_network_path
const HNDP_BIGM_N_MINUS_ONE = :n_minus_one_most_expensive
const HNDP_BIGM_FIXED_NETWORK_PATH_CURRENT_COST = :fixed_network_path_current_cost
const HNDP_BIGM_CURRENT_COST_MARGIN = 0.1

function _hndp_all_arcs(hndp::HNDPwC)
    return [(src(e), dst(e)) for e in edges(hndp.mygraph)]
end

"""
    _derive_user_big_m_values(hndp, all_arcs, solver, big_m_mode)

Compute one big-M value per user for the arc-based strong-duality and BlC
models. The current implementation intentionally uses MIP solves for the
fixed-network path bound, because this keeps the logic uniform for constrained
shortest paths with optional weight limits.
"""
function _derive_user_big_m_values(hndp::HNDPwC, all_arcs, solver::SolverWrapper, big_m_mode::Symbol)
    big_m_mode in (HNDP_BIGM_FIXED_NETWORK_PATH, HNDP_BIGM_FIXED_NETWORK_PATH_CURRENT_COST, HNDP_BIGM_N_MINUS_ONE) ||
        throw(ArgumentError("Unknown HNDP big-M mode $(big_m_mode)."))

    values = Dict{String,Float64}()
    for user in hndp.users
        uname = string(user.uname)
        if big_m_mode in (HNDP_BIGM_FIXED_NETWORK_PATH, HNDP_BIGM_FIXED_NETWORK_PATH_CURRENT_COST)
            path_cost = _fixed_network_path_cost(user, hndp, all_arcs, solver)
            if isnothing(path_cost)
                fallback_bound = _n_minus_one_user_bound(user, hndp, all_arcs)
                @warn "No feasible path exists in the fixed network for user $(uname). Falling back to the n-1 heuristic bound $(fallback_bound) for the HNDP big-M value."
                values[uname] = fallback_bound
            else
                values[uname] = path_cost + 1.0
            end
        else
            costs = sort([user.mcost[a...] for a in all_arcs], rev=true)
            n_take = min(length(costs), max(nv(hndp.mygraph) - 1, 1))
            values[uname] = sum(costs[1:n_take])
        end
    end
    return values
end

"""Create the HNDP Big-M callback used by BlC-family formulations."""
function _hndp_big_m_function(big_m_by_user::Dict{String,Float64}, big_m_mode::Symbol)
    return function (a, uname, current_cost=nothing, x_values=nothing)
        base = get(big_m_by_user, string(uname), 0.0)
        if big_m_mode == HNDP_BIGM_FIXED_NETWORK_PATH_CURRENT_COST && !isnothing(current_cost)
            raw_big_m = base - Float64(current_cost) + HNDP_BIGM_CURRENT_COST_MARGIN
            if raw_big_m < 0.0
                @warn "Dynamic HNDP Big-M became negative; clamping to zero." resource=a user=uname base_bound=base current_cost=current_cost margin=HNDP_BIGM_CURRENT_COST_MARGIN
                return 0.0
            end
            return raw_big_m
        end
        return base
    end
end

"""
    _fixed_network_path_cost(user, hndp, all_arcs, solver)

Solve the follower problem on the fixed network only, i.e. with all decision
arcs removed. We only use the resulting objective value as a valid path-cost
bound; because costs are assumed to be nonnegative, potential zero-cost cycles
do not invalidate the bound.
"""
function _fixed_network_path_cost(user::User, hndp::HNDPwC, all_arcs, solver::SolverWrapper)
    model = Model(() -> get_next_optimizer(solver))
    if solver isa GurobiSolver
        set_optimizer_attribute(model, "DualReductions", 0)
    end
    @variable(model, flow[a in all_arcs], Bin)

    for a in hndp.edgeA
        @constraint(model, flow[a] == 0, base_name = "forbid_$(user.uname)_$(a)")
    end

    if !isnothing(user.weighlimit)
        @constraint(
            model,
            sum(user.mweight[a...] * flow[a] for a in all_arcs) <= user.weighlimit,
            base_name = "weight_$(user.uname)",
        )
    end

    for node in vertices(hndp.mygraph)
        rhs = node == user.origin ? 1 : (node == user.destination ? -1 : 0)
        outgoing = sum((flow[(node, neigh)] for neigh in outneighbors(hndp.mygraph, node)); init=0.0)
        incoming = sum((flow[(neigh, node)] for neigh in inneighbors(hndp.mygraph, node)); init=0.0)
        @constraint(model, outgoing - incoming == rhs, base_name = "flow_$(user.uname)_$(node)")
    end

    @objective(model, Min, sum(user.mcost[a...] * flow[a] for a in all_arcs))
    set_silent(model)
    optimize!(model)

    status = termination_status(model)
    if status == MOI.OPTIMAL || status == MOI.LOCALLY_SOLVED
        return objective_value(model)
    elseif status == MOI.INFEASIBLE || status == MOI.INFEASIBLE_OR_UNBOUNDED
        return nothing
    end
    throw(ArgumentError("Unexpected status $(status) while computing fixed-network big-M for user $(user.uname)."))
end

function _n_minus_one_user_bound(user::User, hndp::HNDPwC, all_arcs)
    costs = sort([user.mcost[a...] for a in all_arcs], rev=true)
    n_take = min(length(costs), max(nv(hndp.mygraph) - 1, 1))
    return Float64(sum(costs[1:n_take]))
end

"""Return a scale-aware tolerance for a fixed-network path-cost bound."""
function _hndp_path_bound_epsilon(bound::Float64)
    # Generated costs are integral, but the path code also supports fractional
    # costs. This tolerance admits paths that are equal
    # to the bound up to floating-point accumulation error without materially
    # widening the feasible path-cost threshold.
    return 1.0e-9 * max(1.0, abs(bound))
end

"""
    _hndp_reverse_dijkstra_distances(graph, costs, destination)

Compute exact lower-bound costs from every node to `destination` in a directed
graph. This is a single-source Dijkstra run on the graph with all arcs
reversed, and is therefore equivalent to a single-sink shortest-path run in
the original graph. It is the admissible remaining-cost heuristic used by
path enumeration.

The path code assumes nonnegative arc costs. Infinite/`typemax(Int)` entries
are treated as unavailable arcs.
"""
function _hndp_reverse_dijkstra_distances(graph, costs, destination::Int)
    n = nv(graph)
    incoming = [Tuple{Int,Float64}[] for _ in 1:n]
    unavailable = typemax(Int)
    for u in vertices(graph), v in outneighbors(graph, u)
        w = costs[u, v]
        wf = Float64(w)
        (w == unavailable || !isfinite(wf)) && continue
        push!(incoming[v], (u, wf))
    end

    distances = fill(Inf, n)
    distances[destination] = 0.0
    queue = [(0.0, destination)]

    while !isempty(queue)
        current, node = queue[1]
        last = pop!(queue)
        if !isempty(queue)
            queue[1] = last
            index = 1
            while true
                left = 2 * index
                right = left + 1
                smallest = index
                left <= length(queue) && queue[left][1] < queue[smallest][1] && (smallest = left)
                right <= length(queue) && queue[right][1] < queue[smallest][1] && (smallest = right)
                smallest == index && break
                queue[index], queue[smallest] = queue[smallest], queue[index]
                index = smallest
            end
        end
        current > distances[node] && continue

        for (predecessor, arc_cost) in incoming[node]
            candidate = current + arc_cost
            if candidate < distances[predecessor]
                distances[predecessor] = candidate
                push!(queue, (candidate, predecessor))
                index = length(queue)
                while index > 1
                    parent = fld(index, 2)
                    queue[parent][1] <= queue[index][1] && break
                    queue[parent], queue[index] = queue[index], queue[parent]
                    index = parent
                end
            end
        end
    end
    return distances
end

mutable struct _HNDPFixedPathLabel
    node::Int
    cost::Float64
    weight::Float64
    active::Bool
end

function _hndp_label_dominates(a::_HNDPFixedPathLabel, b::_HNDPFixedPathLabel)
    return a.cost <= b.cost && a.weight <= b.weight
end

"""Compute the fixed-network shortest path by label setting.

Returns `(:optimal, value)`, `(:infeasible, nothing)`, `(:timeout, nothing)` or
`:unsupported` when the resource data are outside the assumptions of the
label-setting method. Costs and resources must be nonnegative; ignoring an
optional resource constraint is not done here.
"""
function _fixed_arc_labeling_bound(user::User, hndp::HNDPwC, all_arcs, deadline::Float64)
    fixed_arcs = Set(a for a in all_arcs if !(a in hndp.edgeA))
    adjacency = [Tuple{Int,Float64,Float64}[] for _ in vertices(hndp.mygraph)]
    for (u, v) in all_arcs
        (u, v) in fixed_arcs || continue
        time() >= deadline && return (:timeout, nothing)
        cost = Float64(user.mcost[u, v])
        isfinite(cost) || continue
        cost < 0.0 && return :unsupported
        weight = isnothing(user.mweight) ? 0.0 : Float64(user.mweight[u, v])
        isfinite(weight) || return :unsupported
        weight < 0.0 && return :unsupported
        push!(adjacency[u], (v, cost, weight))
    end

    labels = [_HNDPFixedPathLabel[] for _ in vertices(hndp.mygraph)]
    first_label = _HNDPFixedPathLabel(user.origin, 0.0, 0.0, true)
    push!(labels[user.origin], first_label)
    queue = [(0.0, first_label)]

    while !isempty(queue)
        time() >= deadline && return (:timeout, nothing)
        current_cost, label = queue[1]
        last = pop!(queue)
        if !isempty(queue)
            queue[1] = last
            index = 1
            while true
                left = 2 * index
                right = left + 1
                smallest = index
                left <= length(queue) && queue[left][1] < queue[smallest][1] && (smallest = left)
                right <= length(queue) && queue[right][1] < queue[smallest][1] && (smallest = right)
                smallest == index && break
                queue[index], queue[smallest] = queue[smallest], queue[index]
                index = smallest
            end
        end
        label.active || continue
        current_cost > label.cost && continue
        label.node == user.destination && return (:optimal, label.cost)

        for (next_node, arc_cost, arc_weight) in adjacency[label.node]
            next_weight = label.weight + arc_weight
            !isnothing(user.weighlimit) && next_weight > user.weighlimit && continue
            next_label = _HNDPFixedPathLabel(next_node, label.cost + arc_cost, next_weight, true)
            any(existing -> existing.active && _hndp_label_dominates(existing, next_label), labels[next_node]) && continue
            for existing in labels[next_node]
                _hndp_label_dominates(next_label, existing) && (existing.active = false)
            end
            push!(labels[next_node], next_label)
            push!(queue, (next_label.cost, next_label))
            index = length(queue)
            while index > 1
                parent = fld(index, 2)
                queue[parent][1] <= queue[index][1] && break
                queue[parent], queue[index] = queue[index], queue[parent]
                index = parent
            end
        end
    end
    return (:infeasible, nothing)
end

"""Compute the fixed-arc path bound using the requested method.

The default `:labeling` method is exact for nonnegative-cost,
nonnegative-resource shortest paths. `:mip` retains the original generic
formulation as an explicit fallback.
"""
function _fixed_arc_path_bound(user::User, hndp::HNDPwC, all_arcs, solver::SolverWrapper, deadline::Float64; method::Symbol=:labeling)
    method in (:labeling, :mip) || throw(ArgumentError("Unknown fixed path bound method $(method). Use :labeling or :mip."))
    method == :mip && return _fixed_arc_path_bound_mip(user, hndp, all_arcs, solver, deadline)
    start_time = time()
    result = _fixed_arc_labeling_bound(user, hndp, all_arcs, deadline)
    result === :unsupported && return _fixed_arc_path_bound_mip(user, hndp, all_arcs, solver, deadline)
    status, value = result
    runtime = time() - start_time
    status == :optimal && return value, runtime, false, false
    status == :infeasible && return _n_minus_one_user_bound(user, hndp, all_arcs), runtime, true, false
    status == :timeout && return _n_minus_one_user_bound(user, hndp, all_arcs), runtime, true, true
    throw(ArgumentError("Unexpected fixed path labeling status $(status) for user $(user.uname)."))
end

"""
    _fixed_arc_path_bound_mip(user, hndp, all_arcs, solver, deadline)

Compute the path-length threshold used by the path reformulation. JuBiC first
tries to solve the follower problem on the fixed-arc network. If no such path
exists, the function falls back to the `n - 1` heuristic bound and reports that
fallback to the caller. The solve respects the remaining global deadline and
reports whether that budget was exhausted.
"""
function _fixed_arc_path_bound_mip(user::User, hndp::HNDPwC, all_arcs, solver::SolverWrapper, deadline::Float64)
    start_time = time()
    fixed_arcs = Set(a for a in all_arcs if !(a in hndp.edgeA))
    remaining_time = deadline - start_time
    if remaining_time <= 0
        return _n_minus_one_user_bound(user, hndp, all_arcs), 0.0, true, true
    end
    if isempty(fixed_arcs)
        return _n_minus_one_user_bound(user, hndp, all_arcs), time() - start_time, true, false
    end

    model = Model(() -> get_next_optimizer(solver))
    set_time_limit_sec(model, remaining_time)
    set_attribute(model, MOI.NumberOfThreads(), 1)
    @variable(model, flow[a in all_arcs], Bin)

    for a in all_arcs
        if !(a in fixed_arcs)
            @constraint(model, flow[a] == 0, base_name = "forbid_comp_$(user.uname)_$(a)")
        end
    end

    if !isnothing(user.weighlimit)
        @constraint(
            model,
            sum(user.mweight[a...] * flow[a] for a in all_arcs) <= user.weighlimit,
            base_name = "weight_comp_$(user.uname)",
        )
    end

    for node in vertices(hndp.mygraph)
        rhs = node == user.origin ? 1 : (node == user.destination ? -1 : 0)
        outgoing = sum((flow[(node, neigh)] for neigh in outneighbors(hndp.mygraph, node)); init=0.0)
        incoming = sum((flow[(neigh, node)] for neigh in inneighbors(hndp.mygraph, node)); init=0.0)
        @constraint(model, outgoing - incoming == rhs, base_name = "flow_comp_$(user.uname)_$(node)")
    end

    @objective(model, Min, sum(user.mcost[a...] * flow[a] for a in all_arcs))
    set_silent(model)
    optimize!(model)

    status = termination_status(model)
    runtime = time() - start_time
    if status == MOI.OPTIMAL || status == MOI.LOCALLY_SOLVED
        return objective_value(model), runtime, false, false
    elseif status == MOI.INFEASIBLE || status == MOI.INFEASIBLE_OR_UNBOUNDED
        return _n_minus_one_user_bound(user, hndp, all_arcs), runtime, true, false
    elseif status == MOI.TIME_LIMIT
        return _n_minus_one_user_bound(user, hndp, all_arcs), runtime, true, true
    end
    throw(ArgumentError("Unexpected status $(status) while computing the fixed-arc path bound for user $(user.uname)."))
end

struct HNDPPath
    arcs::Vector{Tuple{Int,Int}}
    cost::Float64
    risk::Float64
    weight::Float64
end

struct HNDPPartialLabel
    decision_arcs::Set{Tuple{Int,Int}}
    cost::Float64
    risk::Float64
    weight::Float64
end

function _dominates_decision_label(
    a::HNDPPartialLabel,
    b::HNDPPartialLabel;
    use_weight::Bool,
)
    cost_better = a.cost < b.cost
    same_cost_better_risk = a.cost == b.cost && a.risk <= b.risk
    (cost_better || same_cost_better_risk) || return false
    use_weight && !(a.weight <= b.weight) && return false
    issubset(a.decision_arcs, b.decision_arcs) || return false
    return true
end

"""
    _enumerate_user_paths_v2(user, hndp, length_bound, deadline)

Enumerate all feasible simple paths for one user whose cost is at most
`length_bound`. The DFS keeps a `visited` node set, so paths with cycles are
never generated. This is important because the path reformulation should work on
simple follower paths even if the graph itself contains cycles. The search
stops once the shared global deadline is reached and then returns the paths
found so far together with a timeout flag.
"""
function _enumerate_user_paths_v2(
    user::User,
    hndp::HNDPwC,
    length_bound::Float64,
    deadline::Float64;
    use_decision_arc_dominance::Bool=true,
    heuristic_distances=nothing,
)
    start_time = time()
    effective_bound = length_bound + _hndp_path_bound_epsilon(length_bound)
    # A single reverse-Dijkstra vector gives the exact cost from every node to
    # this user's sink. Floyd-Warshall computed all node pairs separately for
    # every user and was unnecessary for the DFS, which only queries one sink.
    mincostpairs = isnothing(heuristic_distances) ? _hndp_reverse_dijkstra_distances(hndp.mygraph, user.mcost, user.destination) : nothing
    paths = HNDPPath[]
    visited = Set{Int}([user.origin])
    timed_out = false
    decision_arc_set = Set(hndp.edgeA)
    labels_by_node = Dict{Int,Vector{HNDPPartialLabel}}()
    labels_by_node[user.origin] = [HNDPPartialLabel(Set{Tuple{Int,Int}}(), 0.0, 0.0, 0.0)]

    function _prune_or_register_label(node::Int, label::HNDPPartialLabel)
        use_decision_arc_dominance || return false
        bucket = get!(labels_by_node, node, HNDPPartialLabel[])
        use_weight = !isnothing(user.weighlimit)
        for existing in bucket
            if _dominates_decision_label(existing, label; use_weight=use_weight)
                return true
            end
        end
        filter!(existing -> !_dominates_decision_label(label, existing; use_weight=use_weight), bucket)
        push!(bucket, label)
        return false
    end

    function dfs(
        node::Int,
        arcs::Vector{Tuple{Int,Int}},
        cost::Float64,
        risk::Float64,
        weight::Float64,
        traversed_decision_arcs::Set{Tuple{Int,Int}},
    )
        if time() >= deadline
            timed_out = true
            return
        end

        if node == user.destination
            push!(paths, HNDPPath(copy(arcs), cost, risk, weight))
            return
        end

        for next_node in outneighbors(hndp.mygraph, node)
            # Restrict the enumeration to simple paths by preventing node revisits.
            next_node in visited && continue
            edge = (node, next_node)
            edge_cost = user.mcost[edge...]
            edge_weight = isnothing(user.mweight) ? 0.0 : user.mweight[edge...]
            new_cost = cost + edge_cost
            new_weight = weight + edge_weight

            if !isnothing(user.weighlimit) && new_weight > user.weighlimit
                continue
            end
            if new_cost > effective_bound
                continue
            end

            remaining_cost = isnothing(heuristic_distances) ?
                mincostpairs[next_node] : heuristic_distances[next_node]
            if isfinite(remaining_cost) && new_cost + remaining_cost > effective_bound
                continue
            end

            next_decision_arcs = traversed_decision_arcs
            if use_decision_arc_dominance && edge in decision_arc_set
                next_decision_arcs = copy(traversed_decision_arcs)
                push!(next_decision_arcs, edge)
            end

            next_label = HNDPPartialLabel(next_decision_arcs, new_cost, risk + user.mrisk[edge...], new_weight)
            _prune_or_register_label(next_node, next_label) && continue

            push!(arcs, edge)
            push!(visited, next_node)
            dfs(
                next_node,
                arcs,
                new_cost,
                risk + user.mrisk[edge...],
                new_weight,
                next_decision_arcs,
            )
            pop!(arcs)
            delete!(visited, next_node)
            timed_out && return
        end
    end

    dfs(user.origin, Tuple{Int,Int}[], 0.0, 0.0, 0.0, Set{Tuple{Int,Int}}())
    if isempty(paths) && !timed_out
        throw(ArgumentError("No feasible path was enumerated for user $(user.uname) within path bound $(length_bound) (effective bound $(effective_bound)); this indicates an inconsistent network/bound or a path-enumeration bug."))
    end
    return paths, min(time() - start_time, max(0.0, deadline - start_time)), timed_out
end

function _path_precompute_solver(solver::SolverWrapper)
    return solver
end

function _path_precompute_solver(solver::GurobiSolver)
    # Gurobi environments are not thread-safe, so each worker gets its own
    # environment for the precomputation phase.
    return GurobiSolver()
end

function _compute_user_path_data(
    user::User,
    hndp::HNDPwC,
    all_arcs,
    solver::SolverWrapper,
    deadline::Float64;
    use_decision_arc_dominance::Bool=true,
    heuristic_distances=nothing,
    fixed_path_bound_method::Symbol=:labeling,
)
    local_solver = _path_precompute_solver(solver)
    start_time = time()
    bound, bound_runtime, used_fallback, timed_out = _fixed_arc_path_bound(user, hndp, all_arcs, local_solver, deadline; method=fixed_path_bound_method)
    if timed_out
        return (
            bound=bound,
            used_fallback=true,
            paths=HNDPPath[],
            timed_out=true,
            bound_runtime=bound_runtime,
            enumeration_runtime=0.0,
            runtime=min(time() - start_time, max(0.0, deadline - start_time)),
        )
    end

    paths, enum_runtime, timed_out = _enumerate_user_paths_v2(
        user,
        hndp,
        bound,
        deadline;
        use_decision_arc_dominance=use_decision_arc_dominance,
        heuristic_distances=heuristic_distances,
    )
    total_runtime = min(bound_runtime + enum_runtime, max(0.0, deadline - start_time))
    return (
        bound=bound,
        used_fallback=used_fallback,
        paths=paths,
        timed_out=timed_out,
        bound_runtime=bound_runtime,
        enumeration_runtime=enum_runtime,
        runtime=total_runtime,
    )
end

