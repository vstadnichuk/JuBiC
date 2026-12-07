import MathOptInterface as MOI
using JuBiC, JuMP, Test

@testset "Custom subsolver with GBC" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    queries = FollowerQuery[]
    set_subsolver(F, enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS; log=queries))
    for partial in (false, true)
        empty!(queries)
        result = optimize!(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1, partial_decomposition=partial))
        @test result.status == MOI.OPTIMAL
        @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
        @test round.(value(model, x).data) == [1.0, 0.0]
        @test !isempty(queries)
        @test all(q -> q.follower_weight >= 0 && q.leader_weight >= 0, queries)
        @test all(q -> all(>=(0), values(q.resource_costs)), queries)
        @test all(q -> Set(keys(q.available)) == Set([1, 2]), queries)
    end
    # values of a follower with a custom subsolver are not available
    @test_throws ArgumentError value(model, y[1])
end

@testset "Custom subsolver with BlC (user big-M)" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_subsolver(F, enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    set_big_m(F, a -> 100.0)
    result = optimize!(model, BlC(big_m=:user, time_limit=60.0, threads_master=1, threads_sub=1))
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
end

@testset "Failing custom subsolver yields an error status" begin
    model, x, y = build_interface_simple_bilevel()
    set_subsolver(Follower(model, "Sub0"), q -> error("broken subsolver"))
    result = optimize!(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1))
    @test result.status == MOI.OTHER_ERROR
    @test isnothing(result.objective_value)
end

@testset "Bilevel subsolver: BlC with automatic big-M" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    queries = FollowerQuery[]
    set_bilevel_subsolver(F, enumeration_bilevel_oracle([1, 2], simple_follower_response; log=queries))
    result = optimize!(model, BlC(time_limit=60.0, threads_master=1, threads_sub=1))   # no big-M set
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
    @test round.(value(model, x).data) == [1.0, 0.0]
    @test solver_statistics(model).data["Solver"] == "BlCLagSolver"
    @test any(q -> q.follower_weight == -1.0, queries)       # bilevel separation was used

    # with an additional single-level subsolver
    set_subsolver(F, enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    result = optimize!(model, BlC(time_limit=60.0, threads_master=1, threads_sub=1))
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
end

@testset "Bilevel subsolver: GBC with big_m_with_lc" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_bilevel_subsolver(F, enumeration_bilevel_oracle([1, 2], simple_follower_response))
    for partial in (false, true)
        result = optimize!(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1, big_m_with_lc=true, partial_decomposition=partial))
        @test result.status == MOI.OPTIMAL
        @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
    end
    @test optimize!(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1, big_m_with_lc=false)).status == MOI.OPTIMAL
end

@testset "Missing bilevel subsolver yields MOI.INVALID_MODEL" begin
    model, x, y = build_interface_simple_bilevel()
    result = optimize!(model, BlC(big_m=:auto))
    @test result.status == MOI.INVALID_MODEL
    @test any(i -> i.code == :missing_bilevel_subsolver, compatibility_report(model).issues)
    @test optimize!(model, GBC(big_m_with_lc=true)).status == MOI.INVALID_MODEL
end