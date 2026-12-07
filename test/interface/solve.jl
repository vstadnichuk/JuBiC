using JuBiC, JuMP, Test
import MathOptInterface as MOI

# Small thread counts avoid oversubscription warnings in single-threaded test runs.
_gbc(; kwargs...) = GBC(; time_limit=60.0, threads_master=1, threads_sub=1, kwargs...)
_blc(; kwargs...) = BlC(; time_limit=60.0, threads_master=1, threads_sub=1, kwargs...)

@testset "Default solver (GBC) and results" begin
    model, x, y = build_interface_simple_bilevel()
    @test selected_solver(model) isa GBC
    @test termination_status(model) == MOI.OPTIMIZE_NOT_CALLED
    set_solver(model, _gbc())
    result = optimize!(model)
    @test result isa JuBiCResult
    @test result.solver == "GBC"
    @test termination_status(model) == MOI.OPTIMAL
    @test termination_status(model) == MOI.OPTIMAL
    @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)
    @test has_values(model)
    @test round.(value(model, x).data) == [1.0, 0.0]
    @test value(model, y) ≈ [1.0, 0.0]                       # optimistic follower response
    @test value(model, x[1] - x[2] + 10 * y[2]) ≈ 1.0
    @test isfinite(solve_time(model))
    @test solver_statistics(model).data["Solver"] == "GBCSolver"
end

@testset "GBC with and without partial decomposition" begin
    model, x, y = build_interface_simple_bilevel()
    for partial in (false, true)
        result = optimize!(model, _gbc(partial_decomposition=partial))
        @test result.status == MOI.OPTIMAL
        @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
    end
end

@testset "BlC" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_big_m(F, a -> 100.0)
    result = optimize!(model, _blc(big_m=:user))
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
    @test round.(value(model, x).data) == [1.0, 0.0]
    @test solver_statistics(model).data["Solver"] == "BlCSolver"

    # automatic big-M with the bilevel JuMP follower subsolver
    result = optimize!(model, _blc(big_m=:auto, follower=:jump))
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
    @test solver_statistics(model).data["Solver"] == "BlCLagSolver"

    # cost-aware big-M callback
    calls = Ref(0)
    set_big_m(F, (a, cost, xvals) -> (calls[] += 1; 100.0))
    result = optimize!(model, _blc(big_m=:user))
    @test result.status == MOI.OPTIMAL
    @test calls[] > 0
end

@testset "Objective senses and constants" begin
    # maximize the negated leader objective
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "Sub0")
    @variable(F, y[1:2], Bin)
    @constraint(F, y[1] == 1)
    @objective(F, Max, y[1] + y[2])                                   # same as min -y1 - y2
    @linking(F, [a in 1:2], y[a] <= x[a])
    @objective(Upper(model), Max, -x[1] + x[2] - 10 * y[2])
    result = optimize!(model, _gbc())
    @test result.status == MOI.OPTIMAL
    @test isapprox(objective_value(model), -1; atol=GBC_TEST_OBJ_ATOL)

    # constants in the leader objective are kept
    model, x, y = build_interface_simple_bilevel()
    @objective(Upper(model), Min, 5 + x[1] - x[2] + 10 * y[2])
    @test isapprox(objective_value(begin optimize!(model, _gbc()); model end), 6; atol=GBC_TEST_OBJ_ATOL)
end

@testset "Two followers" begin
    model, x, y1, y2 = build_interface_two_follower()
    result = optimize!(model, _gbc())
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 0; atol=GBC_TEST_OBJ_ATOL)
    @test isapprox(value(model, x[1]), 0; atol=1e-6)

    set_big_m(model, (a, f) -> 10.0)
    result = optimize!(model, _blc(big_m=:user))
    @test result.status == MOI.OPTIMAL
    @test isapprox(result.objective_value, 0; atol=GBC_TEST_OBJ_ATOL)
end

@testset "Plain linking-like constraints make the model incompatible" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Lower(model)
    @variable(F, y[1:2], Bin)
    @constraint(F, y[1] == 1)
    @constraint(F, y[1] <= x[1])
    @constraint(F, y[2] <= x[2])
    @objective(F, Min, -y[1] - y[2])
    @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
    @test optimize!(model, _gbc()).status == MOI.INVALID_MODEL
end

@testset "The user model is not modified by solving" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_big_m(F, a -> 100.0)
    nleader = num_variables(model.leader)
    nfollower = num_variables(F.data.model)
    ncons = num_constraints(F.data.model; count_variable_in_set_constraints=true)
    for solver in (_gbc(), _blc(big_m=:user), _gbc(partial_decomposition=false))
        @test optimize!(model, solver).status == MOI.OPTIMAL
    end
    @test num_variables(model.leader) == nleader
    @test num_variables(F.data.model) == nfollower
    @test num_constraints(F.data.model; count_variable_in_set_constraints=true) == ncons
end

@testset "Output options" begin
    model, x, y = build_interface_simple_bilevel()
    folder = JuBiC.repo_local_tempdir("tests", "interface"; prefix="output")
    result = optimize!(model, _gbc(output=OutputOptions(folder=folder, write_logs=true)))
    @test result.status == MOI.OPTIMAL
    @test result.output_folder == folder
    @test isfile(joinpath(folder, "master.lp"))
    @test isfile(joinpath(folder, "master_sol.txt"))
end

@testset "StrongDuality" begin
    _sd(; kwargs...) = StrongDuality(; time_limit=60.0, threads=1, kwargs...)

    model, x, y = build_interface_simple_bilevel()
    result = optimize!(model, _sd())
    @test result.solver == "StrongDuality"
    @test result.status == MOI.OPTIMAL
    @test objective_value(model) ≈ 1.0
    @test round.(value(model, x).data) == [1.0, 0.0]
    @test value(model, y) ≈ [1.0, 0.0]

    set_big_m(Follower(model, "Sub0"), a -> 100.0)
    @test optimize!(model, _sd(product=:big_m)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 1.0

    # two followers, leader constraint, the Getting Started example
    model, x, y1, y2 = build_interface_facility_example()
    @test optimize!(model, _sd()).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
    @test round.(value(model, x).data) == [0.0, 1.0, 1.0]
    @test value(model, y1) ≈ [0.0, 1.0, 0.0]
    @test value(model, y2) ≈ [0.0, 0.0, 1.0]
end

@testset "BlC with follower-specific resource sets" begin
    # customer 2 may only use facilities 2 and 3; the optimum is unchanged (objective 7)
    build() = build_interface_facility_example(customer2_facilities=2:3)
    big_m_2(a) = a in 2:3 ? 10.0 : error("big-M requested for foreign resource $(a)")

    model, x, y1, y2, F1, F2 = build()
    @test optimize!(model, _gbc(integer_objective=true)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0

    set_big_m(F1, a -> 10.0)
    set_big_m(F2, big_m_2)
    @test optimize!(model, _blc(big_m=:user, integer_objective=true)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
    @test round.(value(model, x).data) == [0.0, 1.0, 1.0]
    @test optimize!(model, _blc(big_m=:auto, follower=:jump)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0

    model, x, y1, y2, F1, F2 = build()
    set_bilevel_subsolver(F1, facility_bilevel_oracle([1, 2, 3], 1:3))
    set_bilevel_subsolver(F2, facility_bilevel_oracle([3, 2, 1], 2:3))
    @test optimize!(model, _blc(big_m=:auto)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
end

@testset "Facility example with GBC and BlC" begin
    model, x, y1, y2, F1, F2 = build_interface_facility_example()
    @test optimize!(model, _gbc(integer_objective=true)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
    @test round.(value(model, x).data) == [0.0, 1.0, 1.0]
    set_big_m(model, (a, follower) -> 10.0)
    @test optimize!(model, _blc(big_m=:user, integer_objective=true)).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
end
