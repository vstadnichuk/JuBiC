# Network design tests: the instance generator.
@isdefined(HNDP_TEST_TIME_LIMIT) || include("hndp_tests_common.jl")

"""Layer graphs of all base networks: two copies, transfers at every node, decision arcs on the operator layer."""
function _run_hndp_competition_topology_mode_test()
    for topology in ("sioux_falls", "anaheim", "berlin_mitte_center", "ema", "friedrichshain_center")
        net = generate_network_instance(Dict("topology" => topology, "layered" => true, "risk" => "negative", "nusers" => 1,
                                             "max_cost" => 20, "max_risk" => 20, "max_weight" => 20))
        base = _load_named_base_graph(topology)
        n, g = nv(base), net.instance.mygraph
        @test net.metadata["layered"] == true && net.metadata["topology"] == topology
        @test nv(g) == 2n && ne(g) == 2ne(base) + 2n
        @test length(net.instance.edgeA) == ne(base)
        @test all(a[1] > n && a[2] > n for a in net.instance.edgeA)
        @test all(u.origin <= n && u.destination <= n for u in net.instance.users)
    end
end


"""
The unified generator: the three main settings (layered, risk sign, routing)
and the decision arcs, budgets and names.
"""
function _run_unified_generator_test()
    base = _load_named_base_graph("sioux_falls")
    plain = generate_network_instance(Dict("topology" => "sioux_falls", "nusers" => 2, "seed" => 1))
    h = plain.instance
    @test nv(h.mygraph) == nv(base) && length(h.edgeA) == ne(base)
    @test all(isnothing(u.weighlimit) for u in h.users) && minimum(h.users[1].mrisk) >= 0
    @test isnothing(h.decision_budget)

    csp = generate_network_instance(Dict("topology" => "sioux_falls", "routing" => "constrained_shortest_path", "alpha" => 0.2))
    @test !isnothing(only(csp.instance.users).weighlimit)

    spec = Dict("topology" => "sioux_falls", "layered" => true, "risk" => "negative", "beta" => 0.5,
                "nusers" => 3, "seed" => 2, "availability_budget_count" => 7)
    layered = generate_network_instance(spec)
    g, A = layered.instance.mygraph, Set(layered.instance.edgeA)
    n = nv(base)
    @test nv(g) == 2n && ne(g) == 2ne(base) + 2n
    @test all(a[1] > n && a[2] > n for a in A) && length(A) == ne(base)
    @test all(u.origin <= n && u.destination <= n for u in layered.instance.users)
    user = layered.instance.users[1]
    @test all(user.mrisk[a...] <= 0 for a in A) && all(user.mrisk[src(e), dst(e)] == 0 for e in edges(g) if !((src(e), dst(e)) in A))
    @test all(user.mcost[v, v + n] == 0 && user.mcost[v + n, v] == 0 for v in 1:n)
    @test layered.instance.decision_budget == 7
    @test layered.name == generate_network_instance_name(spec)

    sampled = generate_network_instance(Dict("topology" => "sioux_falls", "decision_arcs" => 10))
    @test length(sampled.instance.edgeA) == 10

    tntp = generate_network_instance(Dict("topology" => "examples/data/Anaheim_net.tntp", "nusers" => 1, "decision_arcs" => 5))
    @test ne(tntp.instance.mygraph) == ne(_load_named_base_graph("anaheim")) && startswith(tntp.name, "Anaheim_")

    config = Dict("parameter_seeds" => [1, 2], "instances" => [Dict("topology" => "sioux_falls", "nusers" => [1, 2])])
    @test length(network_instance_specs(config)) == 4
end

@testset "Generator settings" begin _run_unified_generator_test() end
@testset "Layer graphs of all base networks" begin _run_hndp_competition_topology_mode_test() end
