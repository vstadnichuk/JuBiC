# Path-based bilevel network design model in Interface syntax.
#
# The follower of each user selects one of the user's enumerated paths instead of
# an arc flow. Only paths that can be optimal are enumerated (see
# `_compute_user_path_data` in hndp_model_generation.jl), so the model is
# equivalent to the arc-flow model.

@isdefined(build_hndp_model) || include("hndp_interface.jl")
@isdefined(generate_network_instance) || include("hndp_generator.jl")

"""
    build_hndp_path_model(hndp; enumeration_time_limit = 300.0,
                          use_decision_arc_dominance = true) -> (model, info)

Enumerate the candidate paths of every user and build the bilevel model with
one binary path variable ``λ_p`` per path:

- follower ``u``: ``\\min \\sum_p c_p λ_p`` s.t. ``\\sum_p λ_p = 1``, with the
  linking constraints ``λ_p \\le x_a`` for every decision arc ``a`` of ``p``,
- leader: ``\\min \\sum_a p_a x_a + \\sum_u \\sum_p r_p λ_p``, with the decision
  groups and the budget of `hndp`.

The big-M values are ``\\max_p c_p - \\hat c`` for the cuts of BlC with the
current cost ``\\hat c``, and ``\\max_p c_p - \\min_p c_p + 1`` otherwise, which also
bounds the duals of the linking constraints for `StrongDuality(product = :big_m)`.
Solve the model with any solver; `StrongDuality` gives the path-based
single-level formulation.

`info` contains `enum_runtime` (seconds), `path_counts` (per user), and
`complete` (`false` if the enumeration was stopped by the time limit; the model
is then not built and `model` is `nothing`).
"""
function build_hndp_path_model(hndp::HNDPwC; enumeration_time_limit::Real=300.0,
                               use_decision_arc_dominance::Bool=true, solver=GurobiSolver())
    all_arcs = _hndp_all_arcs(hndp)
    start, deadline = time(), time() + enumeration_time_limit
    paths = Dict{String,Vector{HNDPPath}}()
    for user in hndp.users
        data =_compute_user_path_data(user, hndp, all_arcs, solver, deadline;
            use_decision_arc_dominance=use_decision_arc_dominance)
        if data.timed_out || isempty(data.paths)
            return nothing, (enum_runtime=time() - start, path_counts=Dict(k => length(v) for (k, v) in paths), complete=false)
        end
        paths[string(user.uname)] = data.paths
    end
    info = (enum_runtime=time() - start, path_counts=Dict(k => length(v) for (k, v) in paths), complete=true)

    model = JuBiCModel()
    decision = Set(hndp.edgeA)
    x = _add_hndp_leader!(model, hndp)
    leader_cost = AffExpr(0.0)
    for a in hndp.edgeA
        add_to_expression!(leader_cost, hndp.edge_price[a], x[a])
    end
    for (k, user) in enumerate(hndp.users)
        P = paths[string(user.uname)]
        if !any(a in decision for path in P for a in path.arcs)
            # the response does not depend on the leader: the cheapest path, best for the leader on ties
            cmin = minimum(path.cost for path in P)
            add_to_expression!(leader_cost, minimum(path.risk for path in P if path.cost <= cmin + 1e-9))
            continue
        end
        F = Follower(model, hndp_follower_name(k))
        λ = @variable(F, [p in eachindex(P)], Bin, base_name = "λ_$(user.uname)")
        @constraint(F, sum(λ) == 1)
        @objective(F, Min, sum(P[p].cost * λ[p] for p in eachindex(P)))
        for p in eachindex(P), a in P[p].arcs
            a in decision && add_linking_constraint!(F, (p, a), λ[p] - x[a], :le)
        end
        add_to_expression!(leader_cost, sum(P[p].risk * λ[p] for p in eachindex(P)))
        set_big_m(F, _PathBigM(maximum(path.cost for path in P), minimum(path.cost for path in P)))
    end
    @objective(Upper(model), Min, leader_cost)
    return model, info
end

"""Big-M of a path follower: `(a)` and the cost-aware `(a, cost, x_values)`."""
struct _PathBigM <: Function
    max_cost::Float64
    min_cost::Float64
end
(b::_PathBigM)(key) = b.max_cost - b.min_cost + 1
(b::_PathBigM)(key, cost, x_values) = b.max_cost - cost