# The hazmat network design problem (HNDP) modeled with the JuBiC Interface.
#
# The leader (the network operator) decides which decision arcs to build. Each
# user then routes one shipment from its origin to its destination along a
# path of minimal cost in the built network. The leader pays the construction
# cost of the built arcs plus the risk (or minus the profit) of all user paths.
#
#     min   sum_{a in A} d_a x_a + sum_u sum_{a in E} r^u_a y^u_a
#     s.t.  x in {0,1}^A, decision groups and budgets,
#           y^u in argmin { sum_{a in E} c^u_a y_a : y is an o_u-d_u path,
#                           sum_{a in E} w^u_a y_a <= W_u (optional),
#                           y_a <= x_a for a in A }        for every user u
#
# E are all arcs of the graph, A the decision arcs (`hndp.edgeA`); arcs not in
# A always exist.

using JuBiC, JuMP, Graphs

# HNDP instances, generators and the HNDP big-M rules of the Core builders
@isdefined(HNDP_BIGM_FIXED_NETWORK_PATH) || include("hndp_model_generation.jl")

"""Name of the follower of the `k`-th user."""
hndp_follower_name(k::Integer) = "User$(k)"

"""
    build_hndp_model(hndp::HNDPwC; formulation = :arc, availability_budget = nothing,
                     big_m_mode = HNDP_BIGM_FIXED_NETWORK_PATH, strong_duality = false,
                     subsolver = :jump, mip = GurobiSolver()) -> JuBiCModel

Build the bilevel model of the HNDP instance `hndp` with one follower per user,
named `"User1"`, `"User2"`, ...

- `formulation = :arc`: the follower formulation. `:arc` models each user's
  path with arc-flow variables.
- `availability_budget`: if given, at most this many decision arcs are built.
- `big_m_mode`: rule for the big-M values of the Benders-like cuts used by
  `BlC(big_m = :user)`, see `hndp_big_m`. With `nothing`, no big-M values are
  set. `StrongDuality(product = :big_m)` uses the same values as bounds on the
  duals of the linking constraints.
- `strong_duality = true`: the model is built for `StrongDuality`. Throws an
  `ArgumentError` if a user has a weight bound, because the LP relaxation of a
  constrained shortest path problem is not integral.
- `subsolver = :astar`: the follower problems of GBC and BlC are solved by the
  A* search of the Core HNDP code (`hndp_astar_subsolver`) instead of a MIP.
  The A* search needs nonnegative arc costs in every query, so it is not usable
  for instances with negative risk.
"""
function build_hndp_model(hndp::HNDPwC; formulation::Symbol = :arc, availability_budget = nothing,
                          big_m_mode = HNDP_BIGM_FIXED_NETWORK_PATH, strong_duality::Bool = false,
                          subsolver::Symbol = :jump, mip::SolverWrapper = GurobiSolver())
    if strong_duality && any(!isnothing(user.weighlimit) for user in hndp.users)
        throw(ArgumentError("StrongDuality is not exact for the arc formulation with weight bounds " *
                            "(constrained shortest paths). Use the path formulation or another solver."))
    end
    model = JuBiCModel()
    x = _add_hndp_leader!(model, hndp; availability_budget = availability_budget)

    # followers; returns the users' contributions to the leader objective
    risk = if formulation == :arc
        _add_hndp_arc_followers!(model, hndp, x)
    # elseif formulation == :path
    #     _add_hndp_path_followers!(model, hndp, x)
    else
        throw(ArgumentError("Unknown HNDP formulation $(formulation). Supported: :arc."))
    end

    @objective(Upper(model), Min, sum(hndp.edge_price[a] * x[a] for a in hndp.edgeA) + sum(risk))

    if !isnothing(big_m_mode)
        for (name, big_m) in hndp_big_m(hndp; mode = big_m_mode, mip = mip)
            set_big_m(Follower(model, name), big_m)
        end
    end
    if subsolver == :astar
        for (k, user) in enumerate(hndp.users)
            set_subsolver(Follower(model, hndp_follower_name(k)), hndp_astar_subsolver(user, hndp); zero_leader_weight = false)
        end
    elseif subsolver != :jump
        throw(ArgumentError("Unknown subsolver $(subsolver). Supported: :jump, :astar."))
    end
    return model
end

# Leader: which decision arcs are built, with decision groups and budgets.
function _add_hndp_leader!(model::JuBiCModel, hndp::HNDPwC; availability_budget = nothing)
    A = hndp.edgeA
    @variable(Upper(model), x[A], Bin)
    if !isnothing(hndp.decision_groups)
        # the arcs of a group are built together
        for group in hndp.decision_groups, a in group[2:end]
            @constraint(Upper(model), x[a] == x[first(group)])
        end
        # the budget limits the number of built groups
        if !isnothing(hndp.decision_budget)
            @constraint(Upper(model), sum(x[first(group)] for group in hndp.decision_groups if !isempty(group)) <= hndp.decision_budget)
        end
    end
    if !isnothing(availability_budget)
        @constraint(Upper(model), sum(x[a] for a in A) <= availability_budget)
    end
    return x
end

# Arc formulation: one shortest-path problem with arc-flow variables per user.
function _add_hndp_arc_followers!(model::JuBiCModel, hndp::HNDPwC, x)
    g = hndp.mygraph
    E = [(src(e), dst(e)) for e in edges(g)]   # all arcs
    A = hndp.edgeA                             # decision arcs
    risk = AffExpr[]
    for (k, user) in enumerate(hndp.users)
        F = Follower(model, hndp_follower_name(k))
        @variable(F, y[E], Bin)
        for v in vertices(g)
            outflow = sum(y[(v, w)] for w in outneighbors(g, v); init = AffExpr(0.0))
            inflow = sum(y[(w, v)] for w in inneighbors(g, v); init = AffExpr(0.0))
            supply = v == user.origin ? 1 : (v == user.destination ? -1 : 0)
            @constraint(F, outflow - inflow == supply)
        end
        if !isnothing(user.weighlimit)
            @constraint(F, sum(user.mweight[a...] * y[a] for a in E) <= user.weighlimit)
        end
        @objective(F, Min, sum(user.mcost[a...] * y[a] for a in E))
        @linking(F, [a in A], y[a] <= x[a])
        push!(risk, sum(user.mrisk[a...] * y[a] for a in E))
    end
    return risk
end

"""
    hndp_big_m(hndp; mode = HNDP_BIGM_FIXED_NETWORK_PATH, mip = GurobiSolver())
        -> Dict{String,Function}

Big-M values of the Benders-like cuts, computed with the HNDP big-M rules of
the Core builders (`_derive_user_big_m_values`). Returns, for every follower
name (`"User1"`, ...), a function `(a[, cost, x_values]) -> M` for `set_big_m`.

- `HNDP_BIGM_FIXED_NETWORK_PATH`: the cost of the cheapest feasible path
  without decision arcs, plus one (if there is no such path, the
  `HNDP_BIGM_N_MINUS_ONE` value).
- `HNDP_BIGM_N_MINUS_ONE`: the sum of the ``|V| - 1`` largest arc costs.
- `HNDP_BIGM_FIXED_NETWORK_PATH_CURRENT_COST`: the fixed-network value minus
  the follower's current cost (plus a small margin).
"""
function hndp_big_m(hndp::HNDPwC; mode::Symbol = HNDP_BIGM_FIXED_NETWORK_PATH,
                    mip::SolverWrapper = GurobiSolver())
    values = _derive_user_big_m_values(hndp, _hndp_all_arcs(hndp), mip, mode)
    big_m = _hndp_big_m_function(values, mode)
    return Dict{String,Function}(
        hndp_follower_name(k) => (a, cost = nothing, x_values = nothing) -> big_m(a, user.uname, cost, x_values)
        for (k, user) in enumerate(hndp.users)
    )
end

"""
    hndp_astar_subsolver(user::User, hndp::HNDPwC) -> Function

Custom subsolver (see `set_subsolver`) of the follower of `user`, based on the
A* search of the Core HNDP code (`build_hndp_astar_user`). It answers the
queries of GBC and BlC:

- `α = 1, β = 0, k = 0`: a cheapest path with the available decision arcs,
- `α = 0, β = 1, k = 0`: a path of minimal risk,
- `β = 1`: a path minimizing `α c + r + k` (GBC separation).

It does not answer GBC's feasibility-cut queries (`β = 0`, `k ≠ 0`): set it with
`set_subsolver(F, hndp_astar_subsolver(user, hndp); zero_leader_weight = false)`.
Throws an `ArgumentError` if an arc cost of the query is negative.
"""
function hndp_astar_subsolver(user::User, hndp::HNDPwC)
    astar = build_hndp_astar_user(user, hndp, hndp.edgeA)
    params = MIPparam(GurobiSolver(), false, tempdir(), "lp")   # only passed through the Core A* functions
    return function (q::FollowerQuery)
        k_zero = all(iszero, values(q.resource_costs))
        cs = if q.leader_weight == 0 && q.follower_weight > 0 && k_zero
            JuBiC.CostStructure(JuBiC.SUB_PROBLEM_LEVEL)
        elseif q.follower_weight == 0 && q.leader_weight == 1 && k_zero
            JuBiC.CostStructure(JuBiC.MASTER_LEVEL)
        elseif q.leader_weight == 1
            JuBiC.CostStructure(JuBiC.CONNECTOR_BASED, Inf, q.follower_weight, Dict{Any,Float64}(q.resource_costs))
        else
            throw(ArgumentError("The HNDP A* subsolver does not support the query weights α = $(q.follower_weight), β = $(q.leader_weight)."))
        end
        available = Dict(a => (q.available[a] ? 1 : 0) for a in hndp.edgeA)
        result = JuBiC.run_astar(astar, available, cs, params, q.time_limit)
        result.status == JuBiC.LS_NO_SOLUTION && return infeasible_response()
        result.status == JuBiC.LS_TIMEOUT && throw(JuBiC.TimeoutException("A* search of follower $(user.uname) timed out."))
        path = JuBiC.reconstract_path(result.goal)
        used = Set(JuBiC.resources_in_path(path, hndp.edgeA, astar.structure))
        return FollowerResponse(
            used = Dict(a => (a in used ? 1.0 : 0.0) for a in hndp.edgeA),
            follower_objective = JuBiC.path_cost_subs(path, astar),
            leader_objective = JuBiC.path_risk(path, astar),
        )
    end
end