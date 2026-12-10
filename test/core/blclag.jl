using JuBiC, JuMP, Gurobi, Test
import MathOptInterface as MOI

"""HPR master of the simple bilevel example for BlC with automatic big-M (`BlCLagMaster`)."""
function _simple_blclag_master(sub_name)
    A = [1, 2]
    hpr = Model(optimizer)
    @variable(hpr, x[A], Bin)
    @variable(hpr, yh[A], Bin)
    @constraint(hpr, [a in A], yh[a] <= x[a])
    @constraint(hpr, yh[1] == 1)
    @objective(hpr, Min, x[1] - x[2] + 10 * yh[2])
    return BlCLagMaster(hpr, A, Dict(a => x[a] for a in A), [sub_name], Dict(sub_name => @expression(hpr, -sum(yh))))
end

"""Follower of the simple bilevel example as JuMP model: `(model, y, r, c)`."""
function _simple_follower_model()
    sub = Model(optimizer)
    set_silent(sub)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, y[1] == 1)
    c = @expression(sub, -sum(y))
    @objective(sub, Min, c)
    return sub, y, 10 * y[2], c
end

"""Solves the follower for fixed leader values `x` (the oracle of `SubSolverBlCJuMP`)."""
function _simple_follower_oracle(x_vals, params, time_limit)
    oracle = Model(optimizer)
    set_silent(oracle)
    @variable(oracle, y[1:2], Bin)
    @constraint(oracle, [a in 1:2], y[a] <= x_vals[a])
    @constraint(oracle, y[1] == 1)
    @objective(oracle, Min, -y[1] - y[2])
    optimize!(oracle)
    termination_status(oracle) == MOI.OPTIMAL || return false, 0, 0, Dict(1 => 0.0, 2 => 0.0)
    y_vals = Dict(a => value(y[a]) for a in 1:2)
    return true, objective_value(oracle), 10 * y_vals[2], y_vals
end

_blclag_params() = BlCLagparam(GurobiSolver(), false, JuBiC.repo_local_tempdir("tests", "blclag"; prefix="blclag_test"),
    "lp", PARETO_OPTIMALITY_ONLY, true, 60.0)

"""BlC with automatic big-M rejects a follower subsolver that cannot solve bilevel subproblems."""
function test_blclag_requires_bilevel_subsolver()
    sub, y, r, c = _simple_follower_model()
    instance = Instance(_simple_blclag_master("Sub0"), [SubSolverJuMP("Sub0", sub, [1, 2], y, r, c, t -> (false, 0))])
    err = try
        solve_instance!(instance, _blclag_params())
        nothing
    catch e
        e
    end
    @test err isa ErrorException
    @test occursin("requires a bilevel-capable subsolver", sprint(showerror, err))
end

"""The simple bilevel example with the bilevel JuMP subsolver, with an explicit and with the automatic oracle."""
function test_blclag_with_bilevel_jump_subsolver()
    for explicit_oracle in (true, false)
        sub, y, r, c = _simple_follower_model()
        subS = explicit_oracle ?
            SubSolverBlCJuMP("Sub0", sub, [1, 2], y, r, c, _simple_follower_oracle, a -> 100.0) :
            SubSolverBlCJuMP("Sub0", sub, [1, 2], y, r, c, a -> 100.0)
        stats = solve_instance!(Instance(_simple_blclag_master("Sub0"), [subS]), _blclag_params())
        @test termination_status(stats) == MOI.OPTIMAL
        @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
    end
end

@testset "Requires a bilevel subsolver" begin test_blclag_requires_bilevel_subsolver() end
@testset "Bilevel JuMP subsolver" begin test_blclag_with_bilevel_jump_subsolver() end
