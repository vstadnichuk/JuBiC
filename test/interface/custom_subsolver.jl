using JuBiC, JuMP, Test
import MathOptInterface as MOI

_gbc() = GBC(time_limit=60.0, threads_master=1, threads_sub=1)
_blc() = BlC(time_limit=60.0, threads_master=1, threads_sub=1)

"""
The simple example with a custom subsolver (GBC) and a custom bilevel subsolver (BlC with automatic
big-M). Without partial decomposition, x1 = 0 leaves the follower infeasible, so GBC also sends
feasibility-cut queries with leader weight 0.
"""
function test_custom_subsolvers_solve()
    model, x, y = build_interface_simple_bilevel()
    log = FollowerQuery[]
    set_subsolver(Follower(model, "Sub0"), enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS; log=log))
    @test optimize!(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1, partial_decomposition=false)).status == MOI.OPTIMAL
    @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)
    @test any(q -> q.leader_weight == 0, log)
    @test_throws ArgumentError value(model, y[1])          # no follower values without a JuMP model

    model, x, y = build_interface_simple_bilevel()
    set_bilevel_subsolver(Follower(model, "Sub0"), enumeration_bilevel_oracle([1, 2], simple_follower_response))
    @test optimize!(model, _blc()).status == MOI.OPTIMAL
    @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)
    @test solver_statistics(model).data["Solver"] == "BlCLagSolver"
end


"""A subsolver that answers its first `n` queries correctly and then throws (inside the solver's callback)."""
function _failing_after(n)
    calls = Ref(0)
    working = enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS)
    return q -> (calls[] += 1) <= n ? working(q) : error("subsolver failed in query $(calls[])")
end

# Faulty custom subsolvers: each must end the solve with OTHER_ERROR, no
# objective, and the subsolver's error message in the result.
const FAULTY_SUBSOLVERS = [
    # description                           set the subsolver                                                                                 solver   message
    ("subsolver throws",                    F -> set_subsolver(F, q -> error("broken subsolver")),                                          _gbc(),  "broken subsolver"),
    ("subsolver throws in the callback",    F -> set_subsolver(F, _failing_after(2)),                                                       _gbc(),  "subsolver failed in query"),
    ("subsolver returns a wrong type",      F -> set_subsolver(F, q -> 42),                                                                  _gbc(),  "must return a FollowerResponse"),
    ("response misses a resource",          F -> set_subsolver(F, q -> FollowerResponse(used=Dict(1 => 1.0))),                               _gbc(),  "did not report the value of resource 2"),
    ("bilevel subsolver throws",            F -> set_bilevel_subsolver(F, q -> error("broken bilevel subsolver")),                           _blc(),  "broken bilevel subsolver"),
    ("response blocks an unknown resource", F -> set_bilevel_subsolver(F, q -> FollowerResponse(used=Dict(1 => 1.0, 2 => 0.0), blocked=[3])), _blc(), "blocked the unknown resource 3"),
]

function test_errors_propagate()
    for (description, setup, solver, message) in FAULTY_SUBSOLVERS
        model, _, _ = build_interface_simple_bilevel()
        setup(Follower(model, "Sub0"))
        result = optimize!(model, solver)
        ok = result.status == MOI.OTHER_ERROR && isnothing(result.objective_value) &&
             !isnothing(result.error) && occursin(message, result.error)
        ok || @error "Unexpected result for a faulty subsolver ($(description))" result.status result.error
        @test ok
    end
end

@testset "Solving with custom subsolvers" begin test_custom_subsolvers_solve() end
@testset "Errors of custom subsolvers propagate" begin test_errors_propagate() end