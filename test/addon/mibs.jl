using JuBiC, JuMP, BilevelJuMP, Test
import MathOptInterface as MOI

"""The simple bilevel example as BilevelJuMP model, solved through `MibSMaster`."""
function test_mibs_direct()
    model = BilevelModel()
    @variable(Upper(model), x[1:2], Bin)
    @variable(Lower(model), y[1:2], Bin)
    @constraint(Lower(model), [a in 1:2], y[a] <= x[a])
    @constraint(Lower(model), y[1] == 1)
    @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
    @objective(Lower(model), Min, -y[1] - y[2])

    stats = solve_instance!(Instance(MibSMaster(model), nothing), MibSparam(false, logging_folder, JuBiC.RunStats()))
    @test termination_status(stats) == MOI.OPTIMAL
    @test stats.data["Opt"] ≈ 1
end

"""The same example through the Interface: MibS as solver, and BlC with MibS as bilevel subsolver."""
function test_mibs_via_interface()
    model, x, y = build_interface_simple_bilevel()
    for solver in (MibS(time_limit=60.0), BlC(big_m=:auto, follower=:mibs, time_limit=60.0, threads_master=1, threads_sub=1))
        @test optimize!(model, solver).status == MOI.OPTIMAL
        @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)
    end
end

"""MibS receives general linking constraints as written (no transformation)."""
function test_mibs_general_linking()
    for (kind, optimum) in ((:scaled, 1.0), (:aggregated, -1.0))
        model, x, y = build_interface_general_linking(kind)
        @test optimize!(model, MibS(time_limit=60.0)).status == MOI.OPTIMAL
        @test isapprox(objective_value(model), optimum; atol=GBC_TEST_OBJ_ATOL)
        @test !haskey(compatibility_report(model).decisions, :transformed_linking)
    end
end

"""MibS solves models with integer linking, which GBC rejects when compiling."""
function test_mibs_integer_linking()
    model, x, z = build_interface_integer_linking()
    @test optimize!(model, MibS(time_limit=60.0)).status == MOI.OPTIMAL
    @test isapprox(objective_value(model), -1.0; atol=GBC_TEST_OBJ_ATOL)
    s = GBC()
    @test_throws ArgumentError JuBiC.compile_model(model, s, check_compatibility(model, s), GurobiSolver())
end

"""MibS receives coupling constraints in the upper level."""
function test_mibs_coupling()
    model, _, _, _, _, _ = build_interface_coupling_example()
    @test optimize!(model, MibS(time_limit=60.0)).status == MOI.OPTIMAL
    @test isapprox(objective_value(model), 8.0; atol=GBC_TEST_OBJ_ATOL)
end

"""
Follower rows with `<=`, `>=` and `==`: MibS and GBC find the same optimum.

The leader opens facilities x, the follower chooses two open ones (`==`), at
least one of facilities 1 and 2 (`>=`) and at most one of facilities 2 and 3 (`<=`),
at minimum cost.
"""
function test_mibs_mixed_rows()
    model = JuBiCModel()
    A = 1:4
    @variable(Upper(model), x[A], Bin)
    @constraint(Upper(model), sum(x) <= 3)
    F = Follower(model, "f")
    @variable(F, y[A], Bin)
    @constraint(F, sum(y) == 2)
    @constraint(F, y[1] + y[2] >= 1)
    @constraint(F, y[2] + y[3] <= 1)
    @objective(F, Min, 4y[1] + y[2] + 2y[3] + 3y[4])
    @linking(F, [a in A], y[a] <= x[a])
    @objective(Upper(model), Min, sum(x) + 6y[1] + 5y[2] + y[3] + 2y[4])
    @test optimize!(model, GBC(time_limit=60.0, integer_objective=true)).status == MOI.OPTIMAL
    gbc = objective_value(model)
    @test optimize!(model, MibS(time_limit=60.0)).status == MOI.OPTIMAL
    @test isapprox(objective_value(model), gbc; atol=GBC_TEST_OBJ_ATOL)
end

@testset "MibS directly" begin test_mibs_direct() end
@testset "MibS with <=, >= and == follower rows" begin test_mibs_mixed_rows() end
@testset "MibS with coupling constraints" begin test_mibs_coupling() end
@testset "MibS with integer linking" begin test_mibs_integer_linking() end
@testset "MibS with general linking constraints" begin test_mibs_general_linking() end
@testset "MibS through the Interface" begin test_mibs_via_interface() end
