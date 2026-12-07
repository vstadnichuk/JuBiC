# Shared test instances (the simple bilevel example and a two-follower example) used by
# several test groups. Expects `optimizer`, `logging_folder`, and `GBC_TEST_OBJ_ATOL` from testutils.jl.

using JuBiC, JuMP, Gurobi, BilevelJuMP

"""
    generate_gbc_simple_bilevel_instance()

Generate the simple bilevel test instance used for the GBC solver tests.

The upper-level problem is:
    min x1 - x2 + 10 y2

The lower-level problem is:
    min -y1 - y2
    s.t. y1 <= x1, y2 <= x2, y1 = 1

The optimal first-level solution is x1 = 1, x2 = 0, with overall objective 1.
This function returns the decomposed instance with a `Master` and one
`SubSolverJuMP`.
"""
function generate_gbc_simple_bilevel_instance()
    A = [1, 2]
    nsub = "Sub0"

    mm = Model(optimizer)
    @variable(mm, x[A], Bin)
    @objective(mm, Min, x[1] - x[2])
    xdict = Dict(a => x[a] for a in A)
    master = Master(mm, A, xdict, [nsub])

    sub = Model(optimizer)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, cB, y[1] == 1)
    sub_obj = @expression(sub, -sum(y[A]))
    @objective(sub, Min, sub_obj)
    master_sub_obj = 10 * y[2]
    subS = SubSolverJuMP(
        nsub,
        sub,
        A,
        y,
        master_sub_obj,
        sub_obj,
        timelimit -> (false, 0),
    )

    set_silent(sub)
    return Instance(master, [subS])
end

"""
    generate_blc_simple_bilevel_instance()

Generate the corresponding high-point-relaxation instance for the classical BlC
solver on the same simple bilevel problem as
`generate_gbc_simple_bilevel_instance`.

The master is the high-point relaxation, i.e., it contains copies of the
second-level variables and constraints, and the subproblem is the follower model
used for cut generation. The instance has one subproblem and uses a constant big
M value of 100 in the tests.
"""
function generate_blc_simple_bilevel_instance()
    A = [1, 2]
    nsub = "Sub0"

    hpr = Model(optimizer)
    @variable(hpr, x[A], Bin)
    @variable(hpr, yh[A], Bin)
    @constraint(hpr, hpr_link_1, yh[1] <= x[1])
    @constraint(hpr, hpr_link_2, yh[2] <= x[2])
    @constraint(hpr, hpr_fix, yh[1] == 1)
    @objective(hpr, Min, x[1] - x[2] + 10 * yh[2])
    xdict = Dict(a => x[a] for a in A)
    sub_obj_hpr = @expression(hpr, -sum(yh[A]))
    master = BlCMaster(
        hpr,
        A,
        xdict,
        (a, sub_name) -> 100.0,
        [nsub],
        Dict(nsub => sub_obj_hpr),
    )

    sub = Model(optimizer)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, cB, y[1] == 1)
    sub_obj = @expression(sub, -sum(y[A]))
    @objective(sub, Min, sub_obj)
    master_sub_obj = 10 * y[2]
    subS = SubSolverJuMP(
        nsub,
        sub,
        A,
        y,
        master_sub_obj,
        sub_obj,
        timelimit -> (false, 0),
    )

    set_silent(sub)
    return Instance(master, [subS])
end

"""
    generate_blclag_simple_bilevel_instance()

Generate the corresponding high-point-relaxation instance for the BlCLag solver
on the same simple bilevel problem as
`generate_gbc_simple_bilevel_instance`.

As for the classical BlC formulation, the master is the HPR with copied
second-level variables and constraints. In contrast to `BlCMaster`, no big-M
callback is required because the BlCLag solver generates the Benders-like cuts
automatically from the Lagrangian dual.
"""
function generate_blclag_simple_bilevel_instance()
    A = [1, 2]
    nsub = "Sub0"

    hpr = Model(optimizer)
    @variable(hpr, x[A], Bin)
    @variable(hpr, yh[A], Bin)
    @constraint(hpr, hpr_link_1, yh[1] <= x[1])
    @constraint(hpr, hpr_link_2, yh[2] <= x[2])
    @constraint(hpr, hpr_fix, yh[1] == 1)
    @objective(hpr, Min, x[1] - x[2] + 10 * yh[2])
    xdict = Dict(a => x[a] for a in A)
    sub_obj_hpr = @expression(hpr, -sum(yh[A]))
    master = BlCLagMaster(
        hpr,
        A,
        xdict,
        [nsub],
        Dict(nsub => sub_obj_hpr),
    )

    sub = BilevelModel()
    @variable(Upper(sub), x[A], Bin)
    @variable(Lower(sub), y[A], Bin)
    @constraint(Lower(sub), c_link[a in A], y[a] <= x[a])
    @constraint(Lower(sub), cB, y[1] == 1)
    sub_obj = @expression(sub, -sum(y[A]))
    master_sub_obj = @expression(sub, 10 * y[2])
    @objective(Upper(sub), Min, sub_obj)
    @objective(Lower(sub), Min, sub_obj)
    subS = SubSolverMiBS(
        nsub,
        sub,
        A,
        x,
        y,
        master_sub_obj,
        sub_obj,
    )
    return Instance(master, [subS])
end

"""
    two_follower_test()

A simple tests for generating optimality cuts for a bilevel problem with 2 independent followern.
    
# Description

The upper-level problem is:

    min -x1 + y1 + y2
    s.t.
        x1 in {0,1}

The lower-level has 2 followers. The first is:

    min -y1
    s.t.
        y1 <= x1
        y1 in {0,1}
The second is:

    min -y2
    s.t.
        y2 <= 3x1
        y2 in {0,1}

The optimal solution is x1=0. 
"""
function test_gbc_two_follower(; parallel_subsolvers=1)
    # common ressources
    A = [1]

    # names of subs
    nsub1 = "SubTwo1"
    nsub2 = "SubTwo2"

    # master MIP
    mm = Model(optimizer)

    @variable(mm, x[A], Bin)
    @objective(mm, Min, -x[1])
    xdict = Dict(a => x[a] for a in A)
    master = Master(mm, A, xdict, [nsub1, nsub2])

    # subproblem 1
    sub1 = Model(optimizer)

    @variable(sub1, y1[[1]], Bin)
    sub_obj1 = @expression(sub1, -y1[1])
    @objective(sub1, Min, sub_obj1)
    master_sub_obj1 = 1*y1[1]
    subS1 = SubSolverJuMP(
        nsub1,
        sub1,
        A,
        y1,
        master_sub_obj1,
        sub_obj1,
        timelimit -> (false, 0)
    )

    # subproblem 2
    sub2 = Model(optimizer)

    @variable(sub2, y2[[1]], Bin)
    sub_obj2 = @expression(sub2, -y2[1])
    @objective(sub2, Min, sub_obj2)
    master_sub_obj2 = 1*y2[1]
    subS2 = SubSolverJuMP(
        nsub2,
        sub2,
        A,
        y2,
        master_sub_obj2,
        sub_obj2,
        timelimit -> (false, 0)
    )

    # disable output subs
    set_silent(sub1)
    set_silent(sub2)

    model = Instance(master, [subS1, subS2])

    outdir = logging_folder * "/gbc_two_follower_p$(parallel_subsolvers)"
    parameter = GBCparam(
        GurobiSolver(),
        true,
        outdir,
        "lp",
        JuBiC.RunStats(),
        60,
        42,
        2,
        1,
        true,
        PARETO_OPTIMALITY_ONLY,
        true,
        false,
        true,
        1e9,
        0,
        false;
        parallel_subsolvers=parallel_subsolvers,
    )
    parameter.stats.data["enable_output_logs"] = true

    mkpath(outdir)
    stats = solve_instance!(model, parameter)

    @test haskey(stats.data, "Opt") && isapprox(stats.data["Opt"], 0; atol=GBC_TEST_OBJ_ATOL)
    return stats
end

"""
    build_interface_simple_bilevel()

The simple bilevel example (see `generate_gbc_simple_bilevel_instance`) written
with the JuBiC Interface. Returns `(model, x, y)`; the optimum is x = (1, 0),
y = (1, 0) with objective 1.
"""
function build_interface_simple_bilevel()
    model = JuBiCModel()
    A = [1, 2]
    @variable(Upper(model), x[A], Bin)
    F = Follower(model, "Sub0")
    @variable(F, y[1:2], Bin)
    @constraint(F, y[1] == 1)
    @objective(F, Min, -y[1] - y[2])
    @linking(F, [a in A], y[a] <= x[a])
    @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
    return model, x, y
end

"""
    build_interface_two_follower()

The two-follower example of `test_gbc_two_follower` written with the JuBiC
Interface: leader `min -x + y1 + y2`, follower i: `min -yi` s.t. `yi <= x`.
Returns `(model, x, y1, y2)`; the optimum is x = 0 (objective 0).
"""
function build_interface_two_follower()
    model = JuBiCModel()
    @variable(Upper(model), x[1:1], Bin)
    F1 = Follower(model, "SubTwo1")
    @variable(F1, y1[1:1], Bin)
    @objective(F1, Min, -y1[1])
    @linking(F1, [a in 1:1], y1[a] <= x[a])
    F2 = Follower(model, "SubTwo2")
    @variable(F2, y2[1:1], Bin)
    @objective(F2, Min, -y2[1])
    @linking(F2, [a in 1:1], y2[a] <= x[a])
    @objective(Upper(model), Min, -x[1] + y1[1] + y2[1])
    return model, x, y1, y2
end

"""
    build_interface_facility_example()

The two-follower facility example of the Getting Started page: the leader opens
at least two of three facilities, each customer (follower) picks their
preferred open facility. Returns `(model, x, y1, y2, F1, F2)`; the optimum
opens facilities 2 and 3 (objective 7), customer 1 uses 2, customer 2 uses 3.
"""
function build_interface_facility_example(; customer2_facilities=1:3)
    A = 1:3
    A2 = customer2_facilities       # customer 2 may be restricted to a subset
    d = [1, 1, 1]
    r = [5, 1, 4]
    c1 = [1, 2, 3]
    c2 = [3, 2, 1]
    model = JuBiCModel()
    @variable(Upper(model), x[A], Bin)
    @constraint(Upper(model), sum(x[a] for a in A) >= 2)
    F1 = Follower(model, "Customer1")
    @variable(F1, y1[A], Bin)
    @constraint(F1, sum(y1[a] for a in A) == 1)
    @objective(F1, Min, sum(c1[a] * y1[a] for a in A))
    @linking(F1, [a in A], y1[a] <= x[a])
    F2 = Follower(model, "Customer2")
    @variable(F2, y2[A2], Bin)
    @constraint(F2, sum(y2[a] for a in A2) == 1)
    @objective(F2, Min, sum(c2[a] * y2[a] for a in A2))
    @linking(F2, [a in A2], y2[a] <= x[a])
    @objective(Upper(model), Min,
        sum(d[a] * x[a] for a in A) + sum(r[a] * y1[a] for a in A) + sum(r[a] * y2[a] for a in A2))
    return model, x, y1, y2, F1, F2
end

"""
    facility_bilevel_oracle(c, own; r = [5, 1, 4], log = nothing)

Bilevel subsolver of a facility customer with preference costs `c` who may use
the facilities `own`. Checks that the query only contains these facilities.
"""
function facility_bilevel_oracle(c, own; r=[5, 1, 4])
    return function (q::FollowerQuery)
        Set(keys(q.available)) == Set(own) || error("query contains foreign resources: $(collect(keys(q.available)))")
        avail = [a for a in own if q.available[a]]
        best, best_value, best_blocked = nothing, Inf, Int[]
        for mask in 0:(2^length(avail) - 1)
            blocked = [avail[i] for i in eachindex(avail) if (mask >> (i - 1)) & 1 == 1]
            allowed = setdiff(avail, blocked)
            isempty(allowed) && continue
            a = allowed[argmin([c[b] for b in allowed])]
            val = q.follower_weight * c[a] + q.leader_weight * r[a] +
                  sum((q.resource_costs[b] for b in blocked); init=0.0)
            if val < best_value
                best, best_value, best_blocked = a, val, blocked
            end
        end
        isnothing(best) && return infeasible_response()
        return FollowerResponse(used=Dict(a => a == best ? 1.0 : 0.0 for a in own), blocked=best_blocked,
            follower_objective=c[best], leader_objective=r[best])
    end
end

"""
    enumeration_oracle(solutions; log = nothing)

A custom follower subsolver (see `FollowerQuery`) that answers each query by
enumerating the given follower solutions. Each solution is a named tuple
`(used = Dict(resource => 0/1), c = follower objective, r = leader contribution)`.
If `log` is a vector, every query is pushed to it.
"""
function enumeration_oracle(solutions; log=nothing)
    return function (q::FollowerQuery)
        isnothing(log) || push!(log, q)
        best = nothing
        best_value = Inf
        for s in solutions
            any(a -> s.used[a] > 0.5 && !q.available[a], keys(q.available)) && continue
            val = q.follower_weight * s.c + q.leader_weight * s.r +
                  sum(q.resource_costs[a] * s.used[a] for a in keys(q.resource_costs); init=0.0)
            if val < best_value - 1e-9
                best, best_value = s, val
            end
        end
        isnothing(best) && return infeasible_response()
        return FollowerResponse(used=best.used, follower_objective=best.c, leader_objective=best.r)
    end
end

"""Follower solutions of the simple bilevel example: y1 = 1, y2 free; c = -y1 - y2, r = 10 y2."""
const SIMPLE_FOLLOWER_SOLUTIONS = [
    (used=Dict(1 => 1.0, 2 => 0.0), c=-1.0, r=0.0),
    (used=Dict(1 => 1.0, 2 => 1.0), c=-2.0, r=10.0),
]
"""
    enumeration_bilevel_oracle(resources, respond; log = nothing)

A custom *bilevel* follower subsolver (see `FollowerQuery`) that enumerates all
sets of blocked resources. `respond(allowed::Set)` returns the follower's
optimal response `(used = Dict, c = ..., r = ...)` when only the resources in
`allowed` may be used, or `nothing` if the follower is infeasible.
"""
function enumeration_bilevel_oracle(resources, respond; log=nothing)
    return function (q::FollowerQuery)
        isnothing(log) || push!(log, q)
        candidates = [a for a in resources if q.available[a]]
        best = nothing
        best_value = Inf
        for mask in 0:(2^length(candidates) - 1)
            blocked = [candidates[i] for i in eachindex(candidates) if (mask >> (i - 1)) & 1 == 1]
            allowed = Set(a for a in candidates if !(a in blocked))
            response = respond(allowed)
            isnothing(response) && continue
            val = q.follower_weight * response.c + q.leader_weight * response.r +
                  sum(q.resource_costs[a] for a in blocked; init=0.0)
            if val < best_value - 1e-9
                best, best_value = (response, blocked), val
            end
        end
        isnothing(best) && return infeasible_response()
        response, blocked = best
        return FollowerResponse(used=response.used, blocked=blocked, follower_objective=response.c, leader_objective=response.r)
    end
end

"""Optimal follower response of the simple bilevel example for a set of allowed resources."""
function simple_follower_response(allowed)
    1 in allowed || return nothing                       # y1 = 1 needs resource 1
    if 2 in allowed
        return (used=Dict(1 => 1.0, 2 => 1.0), c=-2.0, r=10.0)
    end
    return (used=Dict(1 => 1.0, 2 => 0.0), c=-1.0, r=0.0)
end