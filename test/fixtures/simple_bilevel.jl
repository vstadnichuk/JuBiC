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
    test_gbc_two_follower(; parallel_subsolvers = 1)

Solve a bilevel problem with two independent followers with GBC and test the
optimum (objective 0). Returns the `RunStats`.

The upper-level problem is:

    min -x1 + y1 + y2
    s.t. x1 in {0,1}

Follower i (i = 1, 2) is:

    min -yi
    s.t. yi <= x1, yi in {0,1}

Opening x1 gains the leader 1 but costs 2, so the optimum is x1 = 0.
"""
function test_gbc_two_follower(; parallel_subsolvers=1, integer_obj=false)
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
        integer_obj;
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

"""
    interface_model_variant(name) -> JuBiCModel

Interface models used by the compatibility and mapping tests. All but the
structurally broken ones are the simple bilevel example (follower "Sub0") or
the facility example with additional model parameters:

- `"simple"`, `"big_m"` (big-M 100), `"subsolver"` (custom subsolver),
  `"subsolver_big_m"`, `"bilevel_subsolver"` (custom bilevel subsolver);
- `"two_followers"`, `"one_of_two_bilevel"` (only follower 1 has a bilevel subsolver);
- `"partial_resources"`: facility example, customer 2 linked to facilities 2 and 3 only, big-M 10;
- `"coupled"`: leader constraint with a follower variable;
- `"plain_linking"`: `y <= x` written as a plain follower constraint;
- `"follower_issues"`: leader variables in a follower constraint and objective, two followers in one constraint;
- `"broken_structure"`: unlinked follower, continuous linking variable, quadratic constraint, missing follower objectives;
- `"empty"`.
"""
function interface_model_variant(name::String)
    simple() = first(build_interface_simple_bilevel())
    sub0(model) = Follower(model, "Sub0")
    if name == "simple"
        return simple()
    elseif name == "big_m"
        model = simple(); set_big_m(sub0(model), a -> 100.0); return model
    elseif name == "subsolver"
        model = simple(); set_subsolver(sub0(model), enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS)); return model
    elseif name == "subsolver_big_m"
        model = interface_model_variant("subsolver"); set_big_m(sub0(model), a -> 100.0); return model
    elseif name == "bilevel_subsolver"
        model = simple()
        set_bilevel_subsolver(sub0(model), enumeration_bilevel_oracle([1, 2], simple_follower_response))
        return model
    elseif name == "two_followers"
        return first(build_interface_two_follower())
    elseif name == "one_of_two_bilevel"
        model = first(build_interface_two_follower())
        set_bilevel_subsolver(Follower(model, "SubTwo1"), q -> infeasible_response())
        return model
    elseif name == "partial_resources"
        model = first(build_interface_facility_example(customer2_facilities=2:3))
        set_big_m(model, (a, follower) -> 10.0)
        return model
    elseif name == "coupled"
        model, x, y = build_interface_simple_bilevel()
        @constraint(Upper(model), x[1] + y[2] <= 1)
        return model
    elseif name == "plain_linking"
        model = JuBiCModel()
        @variable(Upper(model), x[1:2], Bin)
        F = Lower(model)
        @variable(F, y[1:2], Bin)
        @constraint(F, [a in 1:2], y[a] <= x[a])
        @objective(F, Min, -y[1] - y[2])
        @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
        return model
    elseif name == "follower_issues"
        model = JuBiCModel()
        @variable(Upper(model), x[1:2], Bin)
        F, G = Follower(model, "u1"), Follower(model, "u2")
        @variable(F, y[1:2], Bin)
        @variable(G, z[1:2], Bin)
        @linking(F, [a in 1:2], y[a] <= x[a])
        @linking(G, [a in 1:2], z[a] <= x[a])
        @constraint(F, y[1] + x[2] <= 1)        # leader variable in a follower constraint
        @constraint(F, y[1] + z[1] <= 1)        # two followers in one constraint
        @objective(F, Min, y[1] + x[1])         # leader variable in the follower objective
        @objective(G, Min, -sum(z))
        @objective(Upper(model), Min, x[1])
        return model
    elseif name == "broken_structure"
        model = JuBiCModel()
        @variable(Upper(model), x, Bin)
        @variable(Follower(model, "unlinked"), y, Bin)
        G = Follower(model, "continuous")
        @variable(G, 0 <= z <= 1)
        add_linking!(G, [1], Dict(1 => z), Dict(1 => x))
        H = Follower(model, "quadratic")
        @variable(H, v[1:2], Bin)
        @constraint(H, v[1] * v[2] <= 1)
        add_linking!(H, [2], Dict(2 => v[1]), Dict(2 => x))
        @objective(Upper(model), Min, x)
        return model
    elseif name == "general_linking"
        return first(build_interface_general_linking(:scaled))
    elseif name == "integer_linking"
        return first(build_interface_integer_linking())
    elseif name == "general_linking_subsolver"
        model = first(build_interface_general_linking(:scaled))
        set_subsolver(sub0(model), enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
        return model
    elseif name == "empty"
        return JuBiCModel()
    end
    error("unknown model variant $(name)")
end

"""
    build_interface_general_linking(kind)

The simple bilevel example with general linking constraints. Returns `(model, x, y)`.

- `:scaled`: `2y[a] <= 3x[a]`, equivalent to `y[a] <= x[a]`; optimum 1 at x = (1, 0), y = (1, 0).
- `:aggregated`: `y1 + y2 <= x1 + x2` (transformed with follower copies of x); the
  follower may now use y1 with x = (0, 1), so the optimum is -1 at x = (0, 1), y = (1, 0).
"""
function build_interface_general_linking(kind::Symbol)
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "Sub0")
    @variable(F, y[1:2], Bin)
    @constraint(F, y[1] == 1)
    @objective(F, Min, -y[1] - y[2])
    if kind == :scaled
        @linking(F, [a in 1:2], 2y[a] <= 3x[a])
    else
        @linking(F, [k in [:sum]], y[1] + y[2] <= x[1] + x[2])
    end
    @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
    return model, x, y
end
"""
    build_interface_integer_linking()

A bilevel model with integer linking, solvable by MibS only. Returns `(model, x, z)`.

The leader chooses x in {0, 1, 2}, the follower maximizes its integer z subject to
z <= x and 2w <= x + 1 (w binary, general linking); the leader minimizes x - 2z + w.
The follower answers z = x, w = 1 if x >= 1 (objectives 0, 0, -1 for x = 0, 1, 2),
so the optimum is -1 at x = 2.
"""
function build_interface_integer_linking()
    model = JuBiCModel()
    @variable(Upper(model), 0 <= x <= 2, Int)
    F = Follower(model, "Sub0")
    @variable(F, 0 <= z <= 2, Int)
    @variable(F, w, Bin)
    @objective(F, Min, -z - w)
    @linking(F, [a in [:z]], z <= x)
    @linking(F, [a in [:w]], 2w <= x + 1)
    @objective(Upper(model), Min, x - 2z + w)
    return model, x, z
end
"""
    build_interface_lp_facility_example(; coupling = :none)

The facility example with continuous follower variables (LP followers, as
needed by BVH). The followers' LPs are integral, so the optima equal those of
`build_interface_facility_example` (objective 7). `coupling`:

- `:none`: no coupling constraint;
- `:single`: `y1[1] <= x[3]`, a coupling constraint of customer 1 only;
- `:joint`: `y1[2] + y2[3] <= 1 + x[1]`, coupling both customers (objective 8).

Returns `(model, x, y1, y2, F1, F2)`.
"""
function build_interface_lp_facility_example(; coupling=:none)
    A = 1:3
    d, r, c1, c2 = [1, 1, 1], [5, 1, 4], [1, 2, 3], [3, 2, 1]
    model = JuBiCModel()
    @variable(Upper(model), x[A], Bin)
    @constraint(Upper(model), sum(x[a] for a in A) >= 2)
    F1 = Follower(model, "Customer1")
    @variable(F1, 0 <= y1[A] <= 1)
    @constraint(F1, sum(y1[a] for a in A) == 1)
    @objective(F1, Min, sum(c1[a] * y1[a] for a in A))
    @linking(F1, [a in A], y1[a] <= x[a])
    F2 = Follower(model, "Customer2")
    @variable(F2, 0 <= y2[A] <= 1)
    @constraint(F2, sum(y2[a] for a in A) == 1)
    @objective(F2, Min, sum(c2[a] * y2[a] for a in A))
    @linking(F2, [a in A], y2[a] <= x[a])
    coupling == :single && @coupling(model, y1[1] <= x[3])
    coupling == :joint && @coupling(model, y1[2] + y2[3] <= 1 + x[1])
    @objective(Upper(model), Min, sum(d[a] * x[a] for a in A) + sum(r[a] * (y1[a] + y2[a]) for a in A))
    return model, x, y1, y2, F1, F2
end

"""
    build_interface_coupling_example()

The facility example with the coupling constraint `y1[2] + y2[3] <= 1 + x[1]`:
unless facility 1 is open, customer 1 may not use facility 2 while customer 2
uses facility 3. The original optimum x = (0, 1, 1) violates it, so the optimum
opens facilities 1 and 2 (objective 8), with y1 = (1, 0, 0) and y2 = (0, 1, 0).
Moving the constraint into the followers would give a different problem.
Returns `(model, x, y1, y2, F1, F2)`.
"""
function build_interface_coupling_example()
    model, x, y1, y2, F1, F2 = build_interface_facility_example()
    @coupling(model, y1[2] + y2[3] <= 1 + x[1])
    return model, x, y1, y2, F1, F2
end