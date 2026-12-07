import MathOptInterface as MOI
using JuBiC, JuMP, Test

_oracle_test_dir(name) = JuBiC.repo_local_tempdir("tests", "oracle"; prefix=name)

@testset "SubSolverOracle API" begin
    params = GBCparam(GurobiSolver(), false, _oracle_test_dir("api"), "lp")
    queries = FollowerQuery[]
    sub = SubSolverOracle("Sub0", [1, 2], enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS; log=queries))

    # follower response for fixed x: only resource 1 available
    feasible, c, r, y = JuBiC.solve_sub_for_x(sub, Dict(1 => 1.0, 2 => 0.0), params, 10.0)
    @test feasible && c == -1.0 && r == 0.0 && y == Dict(1 => 1.0, 2 => 0.0)
    @test last(queries).follower_weight == 1.0 && last(queries).leader_weight == 0.0
    @test last(queries).available == Dict(1 => true, 2 => false)

    # resource 1 is required (y1 = 1), so x1 = 0 is infeasible for the follower
    feasible, _, _, _ = JuBiC.solve_sub_for_x(sub, Dict(1 => 0.0, 2 => 1.0), params, 10.0)
    @test !feasible

    # lower bound on the leader contribution
    @test JuBiC.compute_lower_bound_master_contribution(sub, params, 10.0) == 0.0
    @test last(queries).follower_weight == 0.0 && last(queries).leader_weight == 1.0

    # GBC separation: min g*c + r + k*y. With g = 20: (1,0) -> -20, (1,1) -> -40 + 10 = -30.
    sol = JuBiC.separation!(sub, 5.0, 20.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
    @test sol.obj_second_level == -2.0
    @test sol.obj_first_level == 10.0
    @test sol.obj_compare ≈ -30.0
    @test sort(sol.A_sub) == [1, 2]
    @test sol.vio                                # s = 5 exceeds the minimum -30: violated connector row
    sol = JuBiC.separation!(sub, -40.0, 20.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
    @test !sol.vio
    # resource prices change the minimizer: k_2 = 15 makes (1,0) optimal (-20 < -15)
    sol = JuBiC.separation!(sub, -40.0, 20.0, Dict(1 => 0.0, 2 => 15.0), params, 10.0)
    @test sol.A_sub == [1]
    @test sol.obj_compare ≈ -20.0

    @test !JuBiC.supports_bilevel_subproblem_solver(sub)
    @test_throws ErrorException JuBiC.separation_BlC!(sub, 0.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
end

@testset "SubSolverOracle validates responses" begin
    params = GBCparam(GurobiSolver(), false, _oracle_test_dir("validate"), "lp")
    wrong_type = SubSolverOracle("Bad", [1], q -> 42)
    @test_throws ArgumentError JuBiC.solve_sub_for_x(wrong_type, Dict(1 => 1.0), params, 10.0)
    missing_key = SubSolverOracle("Bad", [1, 2], q -> FollowerResponse(used=Dict(1 => 1.0)))
    @test_throws ArgumentError JuBiC.solve_sub_for_x(missing_key, Dict(1 => 1.0, 2 => 1.0), params, 10.0)
    uses_forbidden = SubSolverOracle("Bad", [1], q -> FollowerResponse(used=Dict(1 => 1.0)))
    @test_throws ArgumentError JuBiC.solve_sub_for_x(uses_forbidden, Dict(1 => 0.0), params, 10.0)
end

@testset "GBC and BlC with SubSolverOracle" begin
    # GBC: the master of the simple example with an oracle follower
    instance = generate_gbc_simple_bilevel_instance()
    oracle_sub = SubSolverOracle("Sub0", [1, 2], enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    params = GBCparam(GurobiSolver(), false, _oracle_test_dir("gbc"), "lp", PARETO_OPTIMALITY_ONLY, 60.0)
    params.stats.data["enable_output_logs"] = false
    stats = solve_instance!(Instance(instance.master, [oracle_sub]), params)
    @test termination_status(stats) == MOI.OPTIMAL
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)

    # BlC with user big-M only needs follower solves for fixed x
    blc_instance = generate_blc_simple_bilevel_instance()
    oracle_sub = SubSolverOracle("Sub0", [1, 2], enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    blc_params = BLCparam(GurobiSolver(), false, _oracle_test_dir("blc"), "lp", 60.0)
    blc_params.stats.data["enable_output_logs"] = false
    stats = solve_instance!(Instance(blc_instance.master, [oracle_sub]), blc_params)
    @test termination_status(stats) == MOI.OPTIMAL
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
end

@testset "SubSolverOracle with bilevel subsolver" begin
    params = BlCLagparam(GurobiSolver(), false, _oracle_test_dir("bilevel"), "lp", 60.0)
    queries = FollowerQuery[]
    bilevel = enumeration_bilevel_oracle([1, 2], simple_follower_response; log=queries)
    sub = SubSolverOracle("Sub0", [1, 2], nothing, bilevel)
    @test JuBiC.supports_bilevel_subproblem_solver(sub)
    @test !JuBiC.supports_bilevel_subproblem_solver(SubSolverOracle("S", [1], q -> infeasible_response()))
    @test_throws ArgumentError SubSolverOracle("S", [1], nothing, nothing)

    # Benders-like separation: max c - Σ_{blocked} k. With k = 0, blocking resource 2 gives c = -1 > -2.
    sol = JuBiC.separation_BlC!(sub, 0.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
    @test last(queries).follower_weight == -1.0 && last(queries).leader_weight == 0.0
    @test sol.A_sub == [2]                       # blocked resources
    @test sol.obj_second_level == -1.0 && sol.obj_first_level == 0.0
    @test sol.obj_compare ≈ -1.0
    @test !sol.vio                               # s = 0 > -1
    sol = JuBiC.separation_BlC!(sub, -5.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
    @test sol.vio
    # blocking resource 2 costs 5 > gain 1: no blocking, c = -2
    sol = JuBiC.separation_BlC!(sub, 0.0, Dict(1 => 0.0, 2 => 5.0), params, 10.0)
    @test isempty(sol.A_sub)
    @test sol.obj_compare ≈ -2.0

    # without a single-level function, follower responses come from the bilevel one
    feasible, c, r, y = JuBiC.solve_sub_for_x(sub, Dict(1 => 1.0, 2 => 1.0), params, 10.0)
    @test feasible && c == -2.0 && r == 10.0 && y == Dict(1 => 1.0, 2 => 1.0)
    @test_throws ErrorException JuBiC.separation!(sub, 0.0, 1.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)

    # a bilevel response that uses a blocked resource is rejected
    bad = SubSolverOracle("Bad", [1, 2], nothing, q -> FollowerResponse(used=Dict(1 => 1.0, 2 => 1.0), blocked=[2]))
    @test_throws ArgumentError JuBiC.separation_BlC!(bad, 0.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
    unknown = SubSolverOracle("Bad", [1, 2], nothing, q -> FollowerResponse(used=Dict(1 => 1.0, 2 => 0.0), blocked=[3]))
    @test_throws ArgumentError JuBiC.separation_BlC!(unknown, 0.0, Dict(1 => 0.0, 2 => 0.0), params, 10.0)
end