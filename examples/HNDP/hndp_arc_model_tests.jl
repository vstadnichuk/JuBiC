# Network design tests: the arc formulation (`build_hndp_model`) with the
# JuBiC solvers and the A* subsolver.
@isdefined(HNDP_TEST_TIME_LIMIT) || include("hndp_tests_common.jl")

"""
Toy instances with known optima: BlC with the HNDP big-M, and StrongDuality for
the instances without weight bounds. With weight bounds, `strong_duality = true`
throws an error.
"""
function _run_arc_toy_instance_test(hndp::HNDPwC, expected_opt::Float64)
    weighted = any(!isnothing(u.weighlimit) for u in hndp.users)
    solvers = Any[BlC(big_m = :user, time_limit = HNDP_TEST_TIME_LIMIT)]
    weighted || push!(solvers, StrongDuality(product = :big_m, time_limit = HNDP_TEST_TIME_LIMIT))
    for s in solvers
        model = build_hndp_model(hndp; strong_duality = s isa StrongDuality)
        optimize!(model, s)
        @test termination_status(model) == MOI.OPTIMAL
        @test objective_value(model) ≈ expected_opt atol = 1e-6
    end
    weighted && @test_throws ArgumentError build_hndp_model(hndp; strong_duality = true)
end

"""The A* subsolver rejects the negative leader costs of the GBC lower-bound query."""
function _run_hndp_astar_negative_master_cost_guard_test()
    hndp = build_toy_hndp_two_users()
    subsolver = build_hndp_astar_user(hndp.users[1], hndp, hndp.edgeA)
    params = GBCparam(GurobiSolver(), false, _hndp_test_tempdir(), "lp", PARETO_OPTIMALITY_ONLY, 60, true)
    @test_throws ArgumentError JuBiC.compute_lower_bound_master_contribution(subsolver, params, HNDP_TEST_TIME_LIMIT)
end

"""
A small instance solved through the batch pipeline (`hndp_model_factory`,
`run_experiments`) with every solver, with JuMP followers and with A* followers.
All runs must be optimal with the same objective.
"""
function _run_arc_all_solvers_test()
    spec = Dict{String,Any}("topology" => "sioux_falls", "decision_arcs" => 8, "nusers" => 1, "seed" => 2,
                            "construction_cost_max" => 10)
    load = () -> generate_network_instance(spec)
    astar = function ()
        net = load()
        return build_hndp_model(net.instance; subsolver = :astar), merge(net.metadata, Dict("formulation" => "arc_astar"))
    end
    models = ["arc" => hndp_model_factory(load, "arc"), "arc_astar" => astar]
    t = HNDP_TEST_TIME_LIMIT
    solvers = [
        "gbc" => GBC(time_limit = t),
        "gbc_no_partial" => GBC(time_limit = t, partial_decomposition = false),
        "blc_user" => BlC(big_m = :user, time_limit = t),
        "blc_auto_jump" => BlC(big_m = :auto, follower = :jump, time_limit = t),
        "sd_indicator" => StrongDuality(time_limit = t),
        "sd_big_m" => Dict{String,Any}("solver" => "StrongDuality", "product" => "big_m", "time_limit" => t),
    ]
    # MibS only if installed (see test/testutils.jl)
    (@isdefined(mibs_available) && mibs_available()) && push!(solvers, "mibs" => MibS(time_limit = t))
    df = run_experiments(models, solvers; folder = _hndp_test_tempdir(), resume = false)
    @test size(df, 1) == length(models) * length(solvers)
    for row in eachrow(df)
        row.status == "OPTIMAL" || @error "Run $(row.experiment_id): status $(row.status), error $(row.error)"
        @test row.status == "OPTIMAL"
    end
    @test all(isapprox.(df.objective_value, first(df.objective_value); atol = 1e-6))
    @test all(df.instance_formulation .== df.model)
end

@testset "Toy instances" begin
    _run_arc_toy_instance_test(build_toy_hndp_two_users(), TOY_TWO_USER_OPT)
    _run_arc_toy_instance_test(build_toy_hndp_two_users_all_decision_arcs(), TOY_ALL_DECISION_OPT)
    _run_arc_toy_instance_test(build_toy_hndp_weighted_user(), TOY_WEIGHTED_OPT)
end
@testset "All solvers" begin _run_arc_all_solvers_test() end
@testset "A* subsolver" begin _run_hndp_astar_negative_master_cost_guard_test() end
