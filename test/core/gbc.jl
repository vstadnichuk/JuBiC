using JuBiC, JuMP, Gurobi, Test
import MathOptInterface as MOI

_gbc_test_tempdir() = JuBiC.repo_local_tempdir("tests", "gbc"; prefix="gbc_test")

"""The simple bilevel example (see `generate_gbc_simple_bilevel_instance`): optimum 1."""
function test_gbc_simple_bilevel()
    model = generate_gbc_simple_bilevel_instance()
    folder = logging_folder * "/gbc_simple_bilevel"
    mkpath(folder)
    parameter = GBCparam(GurobiSolver(), true, folder, "lp", PARETO_OPTIMALITY_ONLY)
    parameter.stats.data["enable_output_logs"] = true

    stats = solve_instance!(model, parameter)
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
end

"""Write the simple instance to files, read it back, and solve the copy."""
function test_gbc_solver_instance_io_roundtrip()
    export_dir = _gbc_test_tempdir()
    output_GBC_solver_instance(generate_gbc_simple_bilevel_instance(), export_dir)
    @test isfile(joinpath(export_dir, "master.lp"))
    @test isfile(joinpath(export_dir, "sub_Sub0.lp"))
    @test isfile(joinpath(export_dir, "metadata.json"))

    imported = read_GBC_solver_instance(export_dir, GurobiSolver())
    @test imported.master isa Master
    @test only(imported.subproblems) isa SubSolverJuMP
    parameter = GBCparam(GurobiSolver(), true, _gbc_test_tempdir(), "lp", PARETO_OPTIMALITY_ONLY)
    stats = solve_instance!(imported, parameter)
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
end

"""
Feasibility cuts. The leader minimizes x1 + x2, but the follower

    min 100  s.t.  y1 + y2 = 2,  y1 <= x1,  y2 <= x2

is infeasible unless both resources are open. Without feasibility cuts the
master stays at x = (0, 0); the optimum x = (1, 1) with objective 2 is only
reached through them.
"""
function test_gbc_feasibility_cuts()
    A = [1, 2]
    mm = Model(optimizer)
    @variable(mm, x[A], Bin)
    @objective(mm, Min, x[1] + x[2])
    master = Master(mm, A, Dict(a => x[a] for a in A), ["SubFeas0"])

    sub = Model(optimizer)
    set_silent(sub)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, y[1] + y[2] == 2)
    sub_obj = @expression(sub, AffExpr(100))
    @objective(sub, Min, sub_obj)
    subS = SubSolverJuMP("SubFeas0", sub, A, y, AffExpr(0), sub_obj, timelimit -> (false, 0))

    parameter = GBCparam(GurobiSolver(), false, _gbc_test_tempdir(), "lp", PARETO_OPTIMALITY_ONLY)
    stats = solve_instance!(Instance(master, [subS]), parameter)
    @test termination_status(stats) == MOI.OPTIMAL
    @test isapprox(stats.data["Opt"], 2; atol=GBC_TEST_OBJ_ATOL)
    @test stats.data["NFeasCuts"] >= 1
    @test round.(value.(x).data) == [1.0, 1.0]
end

@testset "Simple bilevel example" begin test_gbc_simple_bilevel() end
@testset "Instance files round trip" begin test_gbc_solver_instance_io_roundtrip() end
@testset "Feasibility cuts" begin test_gbc_feasibility_cuts() end
@testset "Two followers" begin test_gbc_two_follower() end
