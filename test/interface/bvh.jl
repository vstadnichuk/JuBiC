import MathOptInterface as MOI
using JuBiC, JuMP, Test

const BVH_TEST_SOLVER = (; time_limit=60.0, threads_master=1, threads_sub=1)

"""
Followers that share a coupling constraint become one BVH follower; a coupling
constraint of a single follower is added to that follower's response model only.
"""
function test_bvh_follower_merging()
    function compiled_followers(coupling)
        model = first(build_interface_lp_facility_example(; coupling))
        report = check_compatibility(model, BVH())
        compiled = JuBiC.compile(model, BVH(), report, GurobiSolver())
        subs = compiled.instance.subproblems
        return report.decisions[:followers], Dict(s.name => (length(s.members), length(s.response_rows)) for s in subs)
    end
    none_decision, none_subs = compiled_followers(:none)
    single_decision, single_subs = compiled_followers(:single)
    joint_decision, joint_subs = compiled_followers(:joint)
    @test failed_checks(
        "no coupling: one follower each" => none_decision == Dict("Customer1" => ["Customer1"], "Customer2" => ["Customer2"]),
        "no coupling: three linking rows each" => none_subs == Dict("Customer1" => (1, 3), "Customer2" => (1, 3)),
        "single coupling: not merged" => keys(single_decision) == keys(none_decision),
        "single coupling: row of customer 1 only" => single_subs == Dict("Customer1" => (1, 4), "Customer2" => (1, 3)),
        "joint coupling: merged" => joint_decision == Dict("Customer1+Customer2" => ["Customer1", "Customer2"]),
        "joint coupling: one response model" => joint_subs == Dict("Customer1+Customer2" => (2, 7)),
    ) == String[]
end

"""
BVH solves LP-follower models with and without coupling constraints, partial
decomposition, custom subsolvers and parallel separation to the optima of
StrongDuality, and rejects integer followers.
"""
function test_bvh_solves()
    checks = Pair{String,Bool}[]
    for coupling in (:none, :single, :joint)
        reference = first(build_interface_lp_facility_example(; coupling))
        optimize!(reference, StrongDuality(time_limit=60.0, threads=1))
        expected = objective_value(reference)
        for pd in (true, false), parallel in (false, true)
            model, x, y1, _, _, _ = build_interface_lp_facility_example(; coupling)
            result = optimize!(model, BVH(; BVH_TEST_SOLVER..., partial_decomposition=pd,
                                         parallel_separation=parallel, parallel_subsolvers=2))
            ok = result.status == MOI.OPTIMAL && isapprox(objective_value(model), expected; atol=1e-5)
            ok || @error "BVH on the LP facility example" coupling pd parallel result.status result.objective_value result.error
            push!(checks, "$(coupling), partial_decomposition=$(pd), parallel=$(parallel)" => ok)
        end
        for pareto in (:core_point, :coefficients)
            model = first(build_interface_lp_facility_example(; coupling))
            result = optimize!(model, BVH(; BVH_TEST_SOLVER..., pareto))
            ok = result.status == MOI.OPTIMAL && isapprox(objective_value(model), expected; atol=1e-5) &&
                 solver_statistics(model).data["BVHParetoFailures"] == 0
            ok || @error "BVH with Pareto cuts on the LP facility example" coupling pareto result.status result.objective_value result.error
            push!(checks, "$(coupling), pareto=$(pareto)" => ok)
        end
        # big-M values bound the duals of the linking constraints: classical cuts without no-good term
        for pareto in (:none, :core_point)
            model, _, _, _, F1, F2 = build_interface_lp_facility_example(; coupling)
            set_big_m(F1, a -> 10.0)
            set_big_m(F2, a -> 10.0)
            result = optimize!(model, BVH(; BVH_TEST_SOLVER..., pareto))
            stats = solver_statistics(model).data
            ok = result.status == MOI.OPTIMAL && isapprox(objective_value(model), expected; atol=1e-5) &&
                 stats["BVHDualBoundFollowers"] == "Customer1, Customer2" && get(stats, "BVHParetoFailures", 0) == 0
            ok || @error "BVH with dual bounds on the LP facility example" coupling pareto result.status result.objective_value result.error stats
            push!(checks, "$(coupling), dual bounds, pareto=$(pareto)" => ok)
        end
    end

    # custom subsolvers answer the follower values; leader and follower values are read back
    model, x, y1, y2, F1, F2 = build_interface_lp_facility_example()
    r = [5, 1, 4]
    for (F, c) in ((F1, [1, 2, 3]), (F2, [3, 2, 1]))
        set_subsolver(F, function (q::FollowerQuery)
            open = [a for a in 1:3 if q.available[a]]
            isempty(open) && return infeasible_response()
            a = open[argmin(c[open])]
            FollowerResponse(used=Dict(b => b == a ? 1.0 : 0.0 for b in 1:3), follower_objective=c[a], leader_objective=r[a])
        end)
    end
    result = optimize!(model, BVH(; BVH_TEST_SOLVER...))
    push!(checks, "custom subsolvers" => result.status == MOI.OPTIMAL && isapprox(objective_value(model), 7.0; atol=1e-5) &&
                                         round.(value(model, x).data) == [0.0, 1.0, 1.0])
    model, x, y1, _, _, _ = build_interface_lp_facility_example()
    optimize!(model, BVH(; BVH_TEST_SOLVER...))
    push!(checks, "follower values" => isapprox(value(model, y1).data, [0.0, 1.0, 0.0]; atol=1e-6))

    # integer followers are rejected
    model = first(build_interface_facility_example())
    push!(checks, "integer follower rejected" => optimize!(model, BVH()).status == MOI.INVALID_MODEL &&
                                                 :integer_follower in [i.code for i in compatibility_report(model).issues])
    @test failed_checks(checks...) == String[]
end

@testset "Follower merging" begin test_bvh_follower_merging() end
@testset "Solving" begin test_bvh_solves() end
