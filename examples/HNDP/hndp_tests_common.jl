# Shared fixtures of the network design tests: includes, toy instances with known optima.
using Test
using JuBiC
using JuMP
using Gurobi
using Graphs

include("hndp_model_generation.jl")
include("hndp_interface.jl")
include("hndp_generator.jl")
include("hndp_path_model.jl")
include("run_hndp_experiments.jl")

const HNDP_TEST_TIME_LIMIT = 60
const TOY_TWO_USER_OPT = -7.0
const TOY_ALL_DECISION_OPT = -7.0
const TOY_WEIGHTED_OPT = -4.0

_hndp_test_tempdir() = JuBiC.repo_local_tempdir("tests", "networks"; prefix="hndp_test")

"""
    hndp_time_limit_test(solver_type)

`GBC` or `BVH` with a time limit of 20 s on an instance with 40 decision arcs and 100 users,
which it does not solve in this time. The run ends with TIME_LIMIT. A reported solution has its
true objective: the same model with the leader decision fixed to it has this optimum. BVH gets the
LP relaxation of the followers, which is integral without weight bounds.
"""
function hndp_time_limit_test(solver_type)
    spec = Dict{String,Any}("topology" => "sioux_falls", "decision_arcs" => 40, "nusers" => 100, "seed" => 0,
                            "construction_cost_max" => 10)
    hndp = generate_network_instance(spec).instance
    lp = solver_type === BVH
    function build()
        m = build_hndp_model(hndp)
        lp || return m
        for k in eachindex(hndp.users), y in Follower(m, hndp_follower_name(k))[:y]
            unset_binary(y)
            set_lower_bound(y, 0.0)
            set_upper_bound(y, 1.0)
        end
        return m
    end
    model = build()
    result = optimize!(model, solver_type(time_limit = 20.0))
    result.status == MOI.TIME_LIMIT || @error "$(solver_type) with a time limit" result.status result.error
    @test result.status == MOI.TIME_LIMIT
    isnothing(result.objective_value) && return
    # the true objective of the reported leader decision
    x = Upper(model)[:x]
    fixed = build()
    xf = Upper(fixed)[:x]
    for a in hndp.edgeA
        @constraint(Upper(fixed), xf[a] == round(value(model, x[a])))
    end
    check = optimize!(fixed, solver_type(time_limit = HNDP_TEST_TIME_LIMIT))
    ok = check.status == MOI.OPTIMAL && isapprox(check.objective_value, result.objective_value; atol = 1e-6)
    ok || @error "$(solver_type) with a time limit: the fixed leader decision does not confirm the objective" result.objective_value check.status check.objective_value check.error
    @test ok
end

"""
    build_toy_hndp_two_users()

Build a small deterministic HNDP instance with two independent user OD-pairs.
Each user has a fixed-network path and a cheaper decision-dependent path. This
lets us test both big-M rules while keeping the instance tiny and reproducible.
"""
function build_toy_hndp_two_users()
    graph = DiGraph(8)
    fixed_arcs = [(1, 2), (2, 4), (5, 6), (6, 8)]
    decision_arcs = [(1, 3), (3, 4), (5, 7), (7, 8)]
    for arc in vcat(fixed_arcs, decision_arcs)
        add_edge!(graph, arc...)
    end

    n = nv(graph)
    risk = zeros(Int, n, n)
    cost = zeros(Int, n, n)
    weight = zeros(Int, n, n)

    cost[1, 2] = 4
    cost[2, 4] = 5
    cost[1, 3] = 2
    cost[3, 4] = 2

    cost[5, 6] = 3
    cost[6, 8] = 4
    cost[5, 7] = 1
    cost[7, 8] = 2

    risk[1, 3] = -5
    risk[3, 4] = -5
    risk[5, 7] = -4
    risk[7, 8] = -4

    users = User[
        User("U1", 1, 4, risk, cost, weight, nothing),
        User("U2", 5, 8, risk, cost, weight, nothing),
    ]
    edge_price = Dict(
        (1, 3) => 3,
        (3, 4) => 3,
        (5, 7) => 2,
        (7, 8) => 3,
    )
    return HNDPwC(graph, users, decision_arcs, edge_price, nothing)
end

"""
    build_toy_hndp_two_users_all_decision_arcs()

Variant of the two-user HNDP test instance without any fixed-arc competitor
network. All arcs are decision arcs, so the path-based model must fall back to
the `n-1` heuristic bound before enumerating feasible paths.
"""
function build_toy_hndp_two_users_all_decision_arcs()
    graph = DiGraph(8)
    all_decision_arcs = [(1, 2), (2, 4), (5, 6), (6, 8), (1, 3), (3, 4), (5, 7), (7, 8)]
    for arc in all_decision_arcs
        add_edge!(graph, arc...)
    end

    n = nv(graph)
    risk = zeros(Int, n, n)
    cost = zeros(Int, n, n)
    weight = zeros(Int, n, n)

    cost[1, 2] = 4
    cost[2, 4] = 5
    cost[1, 3] = 2
    cost[3, 4] = 2

    cost[5, 6] = 3
    cost[6, 8] = 4
    cost[5, 7] = 1
    cost[7, 8] = 2

    risk[1, 3] = -5
    risk[3, 4] = -5
    risk[5, 7] = -4
    risk[7, 8] = -4

    users = User[
        User("U1", 1, 4, risk, cost, weight, nothing),
        User("U2", 5, 8, risk, cost, weight, nothing),
    ]
    edge_price = Dict(
        (1, 2) => 6,
        (2, 4) => 6,
        (5, 6) => 5,
        (6, 8) => 5,
        (1, 3) => 3,
        (3, 4) => 3,
        (5, 7) => 2,
        (7, 8) => 3,
    )
    return HNDPwC(graph, users, all_decision_arcs, edge_price, nothing)
end

"""
    build_toy_hndp_weighted_user()

Build a small weighted HNDP instance with one user. Besides the feasible fixed
and decision paths, the graph also contains a cheaper but overweight path so we
exercise the constrained-shortest-path logic in both the MIP and AStar-based
subsolvers.
"""
function build_toy_hndp_weighted_user()
    graph = DiGraph(5)
    fixed_arcs = [(1, 2), (2, 4)]
    decision_arcs = [(1, 3), (3, 4), (1, 5), (5, 4)]
    for arc in vcat(fixed_arcs, decision_arcs)
        add_edge!(graph, arc...)
    end

    n = nv(graph)
    risk = zeros(Int, n, n)
    cost = zeros(Int, n, n)
    weight = zeros(Int, n, n)

    cost[1, 2] = 4
    cost[2, 4] = 4
    weight[1, 2] = 2
    weight[2, 4] = 2

    cost[1, 3] = 2
    cost[3, 4] = 2
    weight[1, 3] = 2
    weight[3, 4] = 2
    risk[1, 3] = -4
    risk[3, 4] = -4

    cost[1, 5] = 1
    cost[5, 4] = 1
    weight[1, 5] = 4
    weight[5, 4] = 4
    risk[1, 5] = -6
    risk[5, 4] = -6

    users = User[
        User("UW", 1, 4, risk, cost, weight, 5),
    ]
    edge_price = Dict(
        (1, 3) => 2,
        (3, 4) => 2,
        (1, 5) => 2,
        (5, 4) => 2,
    )
    return HNDPwC(graph, users, decision_arcs, edge_price, nothing)
end

