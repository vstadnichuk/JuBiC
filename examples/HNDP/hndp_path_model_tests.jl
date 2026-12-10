# Network design tests: the path formulation (`build_hndp_path_model`), which
# enumerates the candidate paths of every follower. The arc formulation is the
# reference.
@isdefined(HNDP_TEST_TIME_LIMIT) || include("hndp_tests_common.jl")

"""The optimum of the arc formulation: StrongDuality, or BlC with weight bounds."""
function _arc_reference_objective(hndp::HNDPwC)
    weighted = any(!isnothing(u.weighlimit) for u in hndp.users)
    arc = build_hndp_model(hndp; strong_duality = !weighted)
    optimize!(arc, weighted ? BlC(big_m = :user, time_limit = HNDP_TEST_TIME_LIMIT, integer_objective = true) :
                              StrongDuality(product = :big_m, time_limit = HNDP_TEST_TIME_LIMIT))
    @test termination_status(arc) == MOI.OPTIMAL
    return objective_value(arc)
end

"""Instance settings: every combination of the three main generator settings."""
function _generated_test_specs()
    specs = Dict{String,Any}[]
    for layered in (false, true), risk in ("positive", "negative"), routing in ("shortest_path", "constrained_shortest_path")
        spec = Dict{String,Any}("topology" => "sioux_falls", "layered" => layered, "risk" => risk, "routing" => routing,
                                "nusers" => 2, "seed" => 3, "alpha" => 0.3, "construction_cost_max" => 10)
        layered ? (spec["availability_budget_count"] = 10; spec["beta"] = 0.8) : (spec["decision_arcs"] = 15)
        push!(specs, spec)
    end
    return specs
end

"""Every generated instance type: the path formulation with StrongDuality reaches the optimum of the arc formulation."""
function _run_generated_instance_test(spec)
    net = generate_network_instance(spec)
    path, info = build_hndp_path_model(net.instance; enumeration_time_limit = 60.0)
    @test info.complete
    optimize!(path, StrongDuality(product = :big_m, time_limit = HNDP_TEST_TIME_LIMIT))
    reference = _arc_reference_objective(net.instance)
    ok = termination_status(path) == MOI.OPTIMAL && isapprox(objective_value(path), reference; atol = 1e-6)
    ok || @error "Generated instance $(net.name): path $(result(path).status) $(result(path).objective_value), arc $(reference)"
    @test ok
end

"""Toy instances with known optima."""
function _run_path_toy_instance_test(hndp::HNDPwC, expected_opt::Float64)
    path, info = build_hndp_path_model(hndp; enumeration_time_limit = 60.0)
    @test info.complete
    optimize!(path, StrongDuality(product = :big_m, time_limit = HNDP_TEST_TIME_LIMIT))
    @test termination_status(path) == MOI.OPTIMAL
    @test objective_value(path) ≈ expected_opt atol = 1e-6
end

"""A path model in which no user can use a decision arc has no follower and is solved as its leader problem."""
function _run_path_model_without_followers_test()
    spec = Dict("topology" => "sioux_falls", "decision_arcs" => 20, "nusers" => 2, "seed" => 0,
                "construction_cost_max" => 10)
    hndp = generate_network_instance(spec).instance
    model, info = build_hndp_path_model(hndp)
    @test isempty(model.followers)
    optimize!(model, GBC(time_limit = HNDP_TEST_TIME_LIMIT))
    @test termination_status(model) == MOI.OPTIMAL
    @test objective_value(model) ≈ _arc_reference_objective(hndp) atol = 1e-6
end

"""A small instance in the path formulation through the batch pipeline with every solver."""
function _run_path_all_solvers_test()
    spec = Dict{String,Any}("topology" => "sioux_falls", "decision_arcs" => 8, "nusers" => 1, "seed" => 2,
                            "construction_cost_max" => 10)
    load = () -> generate_network_instance(spec)
    t = HNDP_TEST_TIME_LIMIT
    solvers = [
        "gbc" => GBC(time_limit = t),
        "blc_user" => BlC(big_m = :user, time_limit = t),
        "blc_auto_jump" => BlC(big_m = :auto, follower = :jump, time_limit = t),
        "sd_indicator" => StrongDuality(time_limit = t),
        "sd_big_m" => Dict{String,Any}("solver" => "StrongDuality", "product" => "big_m", "time_limit" => t),
    ]
    # MibS only if installed (see test/testutils.jl)
    (@isdefined(mibs_available) && mibs_available()) && push!(solvers, "mibs" => MibS(time_limit = t))
    df = run_experiments(["path" => hndp_model_factory(load, "path")], solvers; folder = _hndp_test_tempdir(), resume = false)
    @test size(df, 1) == length(solvers)
    for row in eachrow(df)
        row.status == "OPTIMAL" || @error "Run $(row.experiment_id): status $(row.status), error $(row.error)"
        @test row.status == "OPTIMAL"
    end
    reference = _arc_reference_objective(load().instance)
    @test all(isapprox.(df.objective_value, reference; atol = 1e-6))
end

@testset "Generated instances" begin foreach(_run_generated_instance_test, _generated_test_specs()) end
@testset "Toy instances" begin
    _run_path_toy_instance_test(build_toy_hndp_two_users(), TOY_TWO_USER_OPT)
    _run_path_toy_instance_test(build_toy_hndp_two_users_all_decision_arcs(), TOY_ALL_DECISION_OPT)
    _run_path_toy_instance_test(build_toy_hndp_weighted_user(), TOY_WEIGHTED_OPT)
end
@testset "Models without followers" begin _run_path_model_without_followers_test() end
@testset "All solvers" begin _run_path_all_solvers_test() end
