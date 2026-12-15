using JuBiC, JuMP
include(joinpath(@__DIR__, "..", "..", "..", "examples", "HNDP", "hndp_path_model.jl"))

# A small instance with constrained shortest path followers
net = generate_network_instance(Dict("topology" => "sioux_falls", "decision_arcs" => 15, "nusers" => 2,
                                     "routing" => "constrained_shortest_path", "alpha" => 0.3, "seed" => 17))
hndp = net.instance

# the bilevel model, with the A* search as subsolver of every follower
model = build_hndp_model(hndp)
for (k, user) in enumerate(hndp.users)
    set_subsolver(Follower(model, hndp_follower_name(k)), hndp_astar_subsolver(user, hndp); zero_leader_weight = false)
end

optimize!(model, GBC(time_limit = 60.0))
println(termination_status(model), " ", objective_value(model))
