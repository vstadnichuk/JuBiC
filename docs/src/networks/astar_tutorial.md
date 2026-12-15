# A* Routing Subsolver

JuBiC offers a generic A* solver wrapper, [`AStarSolver`](../core/astar.md), to
implement various types of labeling algorithms for routing problems. In the
following example, we show how to apply it to solve a constrained shortest path
problem on the follower level. The implementation is in
`examples/HNDP/hndp_astar_wrapper.jl`.

## Step 1: Define the Label

The HNDP label stores the current node, the arc used to reach it, accumulated
weight, and a predecessor pointer for path reconstruction:

```julia
struct HNDPAStarLabel
    node::Int
    arc::Union{Tuple{Int,Int},Nothing}
    weight::Float64
    predecessor::Union{HNDPAStarLabel,Nothing}
end
```

## Step 2: Store Problem Data

HNDP stores graph data and precomputed shortest-path information in
`HNDPAStarStructure`:

```julia
mutable struct HNDPAStarStructure
    graph::DiGraph
    origin::Int
    destination::Int
    max_weight::Float64
    check_cycles::Bool
    mrisk
    mcost
    mweight
    shortest_cost
    shortest_risk
    shortest_weight
    shortest_adaptive
end
```

The structure contains the HNDP graph, the user OD pair, the weight limit, the
cost/risk/weight matrices, and precomputed shortest-path matrices used as
heuristics.

## Step 3: Implement Start and Goal States

HNDP defines the start and end labels from the user origin and destination:

```julia
function start_state(sol::AStarSolver)
    return HNDPAStarLabel(sol.structure.origin, nothing, 0.0, nothing)
end

function end_state(sol::AStarSolver)
    return HNDPAStarLabel(sol.structure.destination, nothing, -1.0, nothing)
end
```

The goal test compares labels by node:

```julia
function isgoal_w(state::HNDPAStarLabel, goal::HNDPAStarLabel, params::SolverParam)
    return state == goal
end
```

## Step 4: Generate Feasible Neighbor Labels

`neighbours_w` expands a partial path over outgoing graph arcs. HNDP first
checks whether the arc is available under the current first-level solution and
then checks the weight bound and cycle rule:

```julia
function neighbours_w(state::HNDPAStarLabel, xsol, structure::HNDPAStarStructure, params::SolverParam)
    neighbours = HNDPAStarLabel[]
    for next_node in outneighbors(structure.graph, state.node)
        arc = (state.node, next_node)
        if !_hndp_edge_allowed(xsol, arc)
            continue
        end

        new_label = HNDPAStarLabel(
            next_node,
            arc,
            state.weight + structure.mweight[arc...],
            state,
        )
        if _hndp_label_feasible(new_label, structure)
            push!(neighbours, new_label)
        end
    end
    return neighbours
end
```

## Step 5: Provide Costs for Different Oracle Calls

JuBiC calls subsolvers in different cost states. HNDP distinguishes:

- `MASTER_LEVEL`: optimize the first-level contribution `risk`.
- `SUB_PROBLEM_LEVEL`: optimize the true follower cost.
- `CONNECTOR_BASED`: optimize the connector-LP reduced cost used by GBC cuts.

```julia
function cost_w(current::HNDPAStarLabel, neighbour::HNDPAStarLabel, structure::HNDPAStarStructure, cs::CostStructure, params::SolverParam)
    if cs.cost_state == MASTER_LEVEL
        return structure.mrisk[current.node, neighbour.node]
    elseif cs.cost_state == SUB_PROBLEM_LEVEL
        return structure.mcost[current.node, neighbour.node]
    end

    @assert cs.cost_state == CONNECTOR_BASED
    reduced_cost =
        structure.mcost[current.node, neighbour.node] * cs.gval +
        structure.mrisk[current.node, neighbour.node]
    return reduced_cost + get(cs.kvals, (current.node, neighbour.node), 0.0)
end
```

The same distinction is used in `prepare(...)` to select or recompute the
heuristic matrix before a solve.

## Step 6: Add Dominance

HNDP labels dominate each other only at the same node. A label is dominated when
it has at least as much weight and at least as much cost as another label:

```julia
function dominate_w(::HNDPAStarLabel, a, b, structure::HNDPAStarStructure, cs::CostStructure, params::SolverParam)
    if a.me.node != b.me.node
        return false
    end

    return a.me.weight >= b.me.weight && a.cost >= b.cost
end
```

## Step 7: Build the JuBiC Subsolver

Finally, HNDP packages the structure into an `AStarSolver`:

```julia
function build_hndp_astar_user(user::User, hndp::HNDPwC, decision_arcs)
    cost_apsp = floyd_warshall_shortest_paths(hndp.mygraph, user.mcost)
    risk_apsp = floyd_warshall_shortest_paths(hndp.mygraph, user.mrisk)

    structure = HNDPAStarStructure(
        hndp.mygraph,
        user.origin,
        user.destination,
        max_weight,
        true,
        user.mrisk,
        user.mcost,
        weight_matrix,
        cost_apsp.dists,
        risk_apsp.dists,
        weight_apsp.dists,
        cost_apsp.dists,
    )

    capacities = Dict(a => 1 for a in decision_arcs)
    return AStarSolver(string(user.uname), decision_arcs, structure, capacities, Inf, false)
end
```

## Step 8: Use It in the Interface Model

`hndp_astar_subsolver(user, hndp)` (in `examples/HNDP/hndp_interface.jl`) wraps
the `AStarSolver` of a follower as a
[custom subsolver](../interface/custom_subsolvers.md), which is set for each
follower of the model with `set_subsolver`
([example3.jl](example3.jl)):

```julia
include("examples/HNDP/hndp_path_model.jl")

net = generate_network_instance(Dict("topology" => "sioux_falls", "decision_arcs" => 15, "nusers" => 2,
                                     "routing" => "constrained_shortest_path", "alpha" => 0.3, "seed" => 17))
hndp = net.instance
model = build_hndp_model(hndp)
for (k, user) in enumerate(hndp.users)
    set_subsolver(Follower(model, hndp_follower_name(k)), hndp_astar_subsolver(user, hndp); zero_leader_weight = false)
end
optimize!(model, GBC(time_limit = 60.0))
```

`build_hndp_model(hndp; subsolver = :astar)` does the same.
`zero_leader_weight = false` states that the A* search cannot answer the
queries of GBC's feasibility cuts, which have leader weight 0 (see
[Custom Subsolvers](../interface/custom_subsolvers.md)).

!!! note
    The implemented A* search requires the objective function of every
    subsolver call to be nonnegative on all arcs. GBC also asks for paths of
    minimal leader cost, so instances with negative leader costs
    (`"risk": "negative"`) need the JuMP followers.
