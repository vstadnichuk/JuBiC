# Unified generator for bilevel network design instances.
#
# One instance is described by a specification (a dictionary, e.g. from JSON)
# with three main settings:
#
#   "layered" => false | true                          network: base network or layer graph
#   "risk"    => "positive" | "negative"               sign of the leader's arc costs r
#   "routing" => "shortest_path" | "constrained_shortest_path"   follower problem
#
# and further settings (ranges, number of users, budgets, ...); see
# `generate_network_instance`.

isdefined(@__MODULE__, :HNDPGeneratedNetwork) || include("hndp_network_generation.jl")

const NETWORK_SPEC_DEFAULTS = Dict{String,Any}(
    "topology" => "sioux_falls",
    "layered" => false,
    "risk" => "positive",
    "routing" => "shortest_path",
    "nusers" => 1,
    "seed" => 0,
    "max_cost" => 100,
    "max_risk" => 100,
    "max_weight" => 100,
    "alpha" => 1.0,
    "beta" => 1.0,
    "decision_arcs" => "all",
    "two_stage" => false,
    "user_parameter_mode" => "shared",
    "construction_cost_min" => 0,
    "construction_cost_max" => 0,
)

"""
    generate_network_instance(spec) -> HNDPGeneratedNetwork

Generate one network design instance from the specification `spec` (a
dictionary with scalar values):

- `"topology"`: base network (`"sioux_falls"`, `"anaheim"`, `"berlin_mitte_center"`,
  `"friedrichshain_center"`, `"ema"`), or the path of a TNTP network file (`*_net.tntp`).
- `"layered"`: `false` for the base network, `true` for a layer graph with a
  competitor layer (where the followers start and end) and an operator layer
  (copies of the base network, transfers in both directions at every node).
- `"risk"`: `"positive"` (risk, e.g. hazmat) or `"negative"` (profit of the leader).
- `"routing"`: `"shortest_path"` or `"constrained_shortest_path"` (path weight
  bounded by ``W_u = ⌈W^{min}_u + α (W^{max} - W^{min}_u)⌉`` with `"alpha"`).
- `"decision_arcs"`: base network only: `"all"` or the number ``k`` of sampled
  decision arcs. On a layer graph, the decision arcs are the operator layer.
- `"risk_arcs"`: `"all"` or `"decision"` (leader costs only on decision arcs).
  Default `"all"` on the base network and `"decision"` on a layer graph.
- `"beta"`: factor for the follower costs of decision arcs (default 1).
- `"nusers"`, `"seed"`, `"max_cost"`, `"max_risk"`, `"max_weight"`,
  `"construction_cost_min"`, `"construction_cost_max"`, `"two_stage"` (risk equal
  to cost), `"user_parameter_mode"` (`"shared"` or `"per_user"`),
  `"availability_budget_count"` or `"availability_budget_fraction"`, `"name"`.
"""
function generate_network_instance(raw_spec::AbstractDict)
    spec = merge(NETWORK_SPEC_DEFAULTS, Dict{String,Any}(String(k) => v for (k, v) in raw_spec))
    layered, routing, risk = Bool(spec["layered"]), String(spec["routing"]), String(spec["risk"])
    routing in ("shortest_path", "constrained_shortest_path") ||
        throw(ArgumentError("routing must be \"shortest_path\" or \"constrained_shortest_path\"."))
    risk in ("positive", "negative") || throw(ArgumentError("risk must be \"positive\" or \"negative\"."))
    risk_arcs = String(get(spec, "risk_arcs", layered ? "decision" : "all"))
    risk_arcs in ("all", "decision") || throw(ArgumentError("risk_arcs must be \"all\" or \"decision\"."))
    mode = String(spec["user_parameter_mode"])
    _validate_user_parameter_mode(mode)
    constrained = routing == "constrained_shortest_path"
    seed, nusers = Int(spec["seed"]), Int(spec["nusers"])
    alpha, beta = Float64(spec["alpha"]), Float64(spec["beta"])

    # network, decision arcs, and the nodes where followers start and end
    base = _load_named_base_graph(String(spec["topology"]))
    n = nv(base)
    if layered
        graph = DiGraph(2n)
        for v in 1:n
            add_edge!(graph, v, v + n)
            add_edge!(graph, v + n, v)
        end
        for e in edges(base)
            add_edge!(graph, src(e), dst(e))
            add_edge!(graph, src(e) + n, dst(e) + n)
        end
        decision = [(src(e) + n, dst(e) + n) for e in edges(base)]
        transfer = Set((v, w) for (v, w) in ((u, u + n) for u in 1:n)) ∪ Set((u + n, u) for u in 1:n)
    else
        graph = base
        k = spec["decision_arcs"]
        decision = k == "all" ? [(src(e), dst(e)) for e in edges(graph)] : _sample_decision_arcs(graph, seed, Int(k))
        transfer = Set{Tuple{Int,Int}}()
    end
    decision_set = Set(decision)

    # arc data of one parameter set
    function arc_data(data_seed)
        c, r, w = _random_arc_matrices(graph, data_seed; max_cost=Int(spec["max_cost"]),
            max_risk=Int(spec["max_risk"]), max_weight=Int(spec["max_weight"]), negative_risk=false)
        Bool(spec["two_stage"]) && (r = copy(c))
        for e in edges(graph)
            a = (src(e), dst(e))
            if a in transfer
                c[a...], w[a...] = 0, 0
            end
            a in decision_set && (c[a...] = round(Int, beta * c[a...]))
            risk_arcs == "decision" && !(a in decision_set) && (r[a...] = 0)
        end
        risk == "negative" && (r .*= -1)
        return c, r, w
    end

    # followers: origins and destinations on the base network (competitor layer)
    rng = MersenneTwister(seed)
    targets = _feasible_od_targets(base)
    max_weight = nv(graph) * Int(spec["max_weight"])
    shared = mode == "shared" ? arc_data(seed) : nothing
    minweights_shared = constrained && !isnothing(shared) ? floyd_warshall_shortest_paths(graph, shared[3]) : nothing
    users = User[]
    for u in 1:nusers
        c, r, w = isnothing(shared) ? arc_data(seed + 1000u) : shared
        minweights = !constrained ? nothing : isnothing(shared) ? floyd_warshall_shortest_paths(graph, w) : minweights_shared
        o, d = _sample_feasible_od_pair(rng, targets)
        bound = constrained ? _compute_weight_bound(minweights, o, d, alpha, max_weight) : nothing
        push!(users, User("U$(u)", o, d, r, c, constrained ? w : nothing, bound))
    end

    # construction costs and budget
    cmin, cmax = Int(spec["construction_cost_min"]), Int(spec["construction_cost_max"])
    cmin <= cmax || throw(ArgumentError("construction_cost_min must be <= construction_cost_max."))
    prices = _sample_edge_prices(graph, seed + 10_000, cmin, cmax)
    edge_price = Dict(a => prices[a] for a in decision)
    fraction, budget = _resolve_availability_budget(length(decision), spec)
    groups = budget < length(decision) ? [[a] for a in decision] : nothing
    instance = HNDPwC(graph, users, decision, edge_price, minweights_shared, groups,
        isnothing(groups) ? nothing : budget)

    name = generate_network_instance_name(spec)

    metadata = Dict{String,Any}(
        "name" => name, "topology" => spec["topology"],
        "layered" => layered, "risk" => risk, "risk_arcs" => risk_arcs, "routing" => routing,
        "nusers" => nusers, "seed" => seed, "alpha" => constrained ? alpha : nothing, "beta" => beta,
        "two_stage" => spec["two_stage"], "user_parameter_mode" => mode,
        "max_cost" => spec["max_cost"], "max_risk" => spec["max_risk"], "max_weight" => spec["max_weight"],
        "construction_cost_min" => cmin, "construction_cost_max" => cmax,
        "availability_budget_fraction" => fraction, "availability_budget_count" => budget,
        "nnodes" => nv(graph), "narcs" => ne(graph), "decision_arcs" => length(decision),
    )
    return HNDPGeneratedNetwork(name, instance, metadata)
end

"""
    generate_network_instance_name(spec) -> String

Name of the instance generated from `spec`, built from the settings (and the
optional `"name"` prefix) without generating it.
"""
function generate_network_instance_name(raw_spec::AbstractDict)
    spec = merge(NETWORK_SPEC_DEFAULTS, Dict{String,Any}(String(k) => v for (k, v) in raw_spec))
    budget = haskey(spec, "availability_budget_count") ? "B$(spec["availability_budget_count"])" :
             haskey(spec, "availability_budget_fraction") ? "Bf$(spec["availability_budget_fraction"])" : ""
    parts = [spec["layered"] ? "layered" : "", spec["risk"] == "negative" ? "neg" : "",
             spec["routing"] == "constrained_shortest_path" ? "csp_a$(spec["alpha"])" : "sp",
             spec["beta"] == 1 ? "" : "b$(spec["beta"])", spec["decision_arcs"] == "all" ? "" : "k$(spec["decision_arcs"])", budget]
    topology = endswith(String(spec["topology"]), ".tntp") ? replace(basename(String(spec["topology"])), r"(_net)?\.tntp$" => "") : String(spec["topology"])
    return join(filter(!isempty, [String(get(spec, "name", "")), topology, parts...,
        "U$(spec["nusers"])", "S$(spec["seed"])"]), "_")
end

"""
    network_instance_specs(config) -> Vector{Dict}

Expand a configuration into single-instance specifications: each entry of
`config["instances"]` is expanded into the Cartesian product of its list-valued
fields, and of `config["parameter_seeds"]` (or the entry's own `"seed"` list).
"""
function network_instance_specs(config::AbstractDict)
    seeds = get(config, "parameter_seeds", [0])
    specs = Dict{String,Any}[]
    for entry in config["instances"]
        entry = Dict{String,Any}(String(k) => v for (k, v) in entry)
        haskey(entry, "seed") || (entry["seed"] = seeds)
        keys_ = sort!(collect(keys(entry)))
        values_ = [entry[k] isa AbstractVector ? entry[k] : [entry[k]] for k in keys_]
        for combination in Iterators.product(values_...)
            push!(specs, Dict{String,Any}(zip(keys_, combination)))
        end
    end
    return specs
end
network_instance_specs(path::AbstractString) = network_instance_specs(JSON.parsefile(path))

"""
    generate_network_instances(config) -> Vector{HNDPGeneratedNetwork}

Generate all instances of a configuration (a dictionary or a JSON file), see
`network_instance_specs`. For large grids, generate the instances one by one
with `generate_network_instance.(network_instance_specs(config))` lazily.
"""
generate_network_instances(config) = [generate_network_instance(s) for s in network_instance_specs(config)]
