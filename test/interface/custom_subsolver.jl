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

"""
Custom subsolver of a customer of the facility example with follower costs `c`: the open facility
with the smallest weighted cost. After `timeout_after` queries it throws a `TimeoutException`, as a
subsolver that exceeds its time limit.
"""
function _facility_subsolver(c; timeout_after=typemax(Int))
    r = [5, 1, 4]
    calls = Ref(0)
    return function (q::FollowerQuery)
        (calls[] += 1) > timeout_after && throw(JuBiC.TimeoutException("subsolver time limit"))
        open = [a for a in 1:3 if q.available[a]]
        isempty(open) && return infeasible_response()
        score(a) = q.follower_weight * c[a] + q.leader_weight * r[a] + q.resource_costs[a]
        a = open[argmin(score.(open))]
        return FollowerResponse(used=Dict(b => b == a ? 1.0 : 0.0 for b in 1:3), follower_objective=c[a], leader_objective=r[a])
    end
end

"""True objective of the facility example for the leader decision `x`."""
function _facility_true_value(x)
    r, c1, c2 = [5, 1, 4], [1, 2, 3], [3, 2, 1]
    open = [a for a in 1:3 if x[a] > 0.5]
    return length(open) + r[open[argmin(c1[open])]] + r[open[argmin(c2[open])]]
end

"""
A subsolver that times out during the separation of a master candidate (GBC and BVH): the
solver adds no cut for it, stops with TIME_LIMIT and reports a solution only with its true
objective (a candidate whose subproblems were all separated), or none.
"""
function test_subsolver_timeout()
    checks = Pair{String,Bool}[]
    # GBC needs binary followers for custom subsolvers, BVH LP followers
    for (label, solver, build) in (("GBC", _gbc(), build_interface_facility_example),
                                   ("BVH", BVH(time_limit=60.0, threads_master=1, threads_sub=1), build_interface_lp_facility_example))
        timeouts = 0
        for n in 1:8
            model, x, _, _, F1, F2 = build()
            set_subsolver(F1, _facility_subsolver([1, 2, 3]))
            set_subsolver(F2, _facility_subsolver([3, 2, 1]; timeout_after=n))
            result = optimize!(model, solver)
            if result.status == MOI.TIME_LIMIT
                timeouts += 1
                ok = isnothing(result.objective_value) ||
                     isapprox(result.objective_value, _facility_true_value(round.(value(model, x).data)); atol=1e-6)
            else
                ok = result.status == MOI.OPTIMAL && isapprox(result.objective_value, 7.0; atol=1e-6)
            end
            ok || @error "Subsolver timeout" label n result.status result.objective_value result.error
            push!(checks, "$(label), timeout after $(n) queries" => ok)
        end
        push!(checks, "$(label): some runs time out" => timeouts > 0)
    end
    @test failed_checks(checks...) == String[]
end

@testset "Solving with custom subsolvers" begin test_custom_subsolvers_solve() end
@testset "Errors of custom subsolvers propagate" begin test_errors_propagate() end
@testset "Subsolver timeout" begin test_subsolver_timeout() end