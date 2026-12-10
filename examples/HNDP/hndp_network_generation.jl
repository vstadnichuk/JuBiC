# Shared helpers of the network instance generators: base networks, random arc
# data, origin-destination sampling, budgets, and saving and reading generated
# instances. The generator itself is `generate_network_instance` in
# hndp_generator.jl.
using JSON
using Random
using Graphs

include("hndp_instances.jl")
"""
    HNDPGeneratedNetwork

Container for a generated HNDP network instance together with the metadata
describing how it was produced. The `instance` field stores the network and user
data only; solver-specific JuBiC models are intentionally built later.
"""
struct HNDPGeneratedNetwork
    name::String
    instance::HNDPwC
    metadata::Dict{String,Any}
end


"""
    write_hndp_generated_networks(generated, output_cfg)

Write generated HNDP networks to disk for debugging and inspection. Each
instance is written into its own folder. The main export is a GEXF file that
embeds node and edge attributes, including user-specific arc data. A companion
`users.json` file stores the realized OD pairs and path-length bounds.
"""
function write_hndp_generated_networks(
    generated::Vector{HNDPGeneratedNetwork},
    output_cfg::Dict{String,Any},
)
    base_folder = String(get(output_cfg, "folder", "examples/HNDP/generated_instances"))
    graph_format = lowercase(String(get(output_cfg, "graph_format", "json")))
    graph_format in ("json", "gexf", "both") ||
        throw(ArgumentError("graph_format must be 'json', 'gexf', or 'both'."))

    mkpath(base_folder)
    for generated_network in generated
        _write_generated_network(generated_network, base_folder, graph_format)
    end
end

function _write_generated_network(
    generated_network::HNDPGeneratedNetwork,
    base_folder::String,
    graph_format::String,
)
    instance_folder = joinpath(base_folder, generated_network.name)
    mkpath(instance_folder)

    if graph_format in ("gexf", "both")
        _write_hndp_gexf(joinpath(instance_folder, "instance.gexf"), generated_network)
    end
    # `instance.json` is the canonical, lossless interchange format.  Keep the
    # older users.json sidecar for compatibility with existing inspection tools.
    _write_hndp_instance_json(joinpath(instance_folder, "instance.json"), generated_network)
    _write_hndp_users_json(joinpath(instance_folder, "users.json"), generated_network)
end

"""
    read_hndp_instance(path)

Read a canonical HNDP instance written by `write_hndp_generated_networks`.
The JSON format is deliberately independent of Julia's graph serialization so
that generated benchmark instances can be archived and reused on another
machine or by another language.
"""
function read_hndp_instance(path::AbstractString)
    data = JSON.parsefile(String(path))
    Int(get(data, "format_version", 0)) in (1, 2) ||
        throw(ArgumentError("Unsupported HNDP instance format in $(path)."))

    nodes = data["nodes"]
    n = length(nodes)
    graph = DiGraph(n)
    for edge_data in data["edges"]
        add_edge!(graph, Int(edge_data["source"]), Int(edge_data["target"]))
    end

    edge_price = Dict{Tuple{Int,Int},Float64}()
    edgeA = Tuple{Int,Int}[]
    for edge_data in data["edges"]
        edge = (Int(edge_data["source"]), Int(edge_data["target"]))
        edge_price[edge] = Float64(get(edge_data, "construction_cost", 0.0))
        Bool(get(edge_data, "decision_arc", false)) && push!(edgeA, edge)
    end

    users = User[]
    for user_data in data["users"]
        cost = zeros(Float64, n, n)
        risk = zeros(Float64, n, n)
        weight = zeros(Float64, n, n)
        for edge_data in user_data["arcs"]
            i, j = Int(edge_data["source"]), Int(edge_data["target"])
            cost[i, j] = Float64(edge_data["cost"])
            risk[i, j] = Float64(edge_data["risk"])
            weight[i, j] = Float64(edge_data["weight"])
        end
        limit = get(user_data, "weight_limit", nothing)
        limit = isnothing(limit) ? nothing : Float64(limit)
        push!(users, User(
            user_data["name"], Int(user_data["origin"]), Int(user_data["destination"]),
            risk, cost, get(user_data, "has_weight", true) ? weight : nothing, limit,
        ))
    end

    # The shortest-weight matrix is a cache, not part of the mathematical
    # instance. Recompute it when a resource limit is present.
    minweights = nothing
    if any(!isnothing(user.weighlimit) for user in users)
        minweights = floyd_warshall_shortest_paths(graph, users[1].mweight)
    end
    raw_groups = get(data, "decision_groups", nothing)
    groups = isnothing(raw_groups) ? nothing :
        [[(Int(arc[1]), Int(arc[2])) for arc in group] for group in raw_groups]
    budget = get(data, "decision_budget", nothing)
    instance = HNDPwC(graph, users, edgeA, edge_price, minweights, groups, budget)
    metadata = Dict{String,Any}(get(data, "metadata", Dict{String,Any}()))
    name = String(get(data, "instance_name", get(metadata, "name", basename(dirname(String(path))))))
    metadata["name"] = name
    metadata["instance_file"] = abspath(String(path))
    return HNDPGeneratedNetwork(name, instance, metadata)
end

function _load_sioux_falls_graph()
    file_path = "examples/data/SF_DNDP_10_base.txt"
    edge_list = parse_Sioux_Falls_csv(file_path)
    return create_graph_from_edges_SiouxFalls(edge_list)
end

function _load_named_base_graph(topology_id::String)
    if topology_id == "sioux_falls"
        return _load_sioux_falls_graph()
    elseif topology_id == "anaheim"
        return _load_tntp_graph("examples/data/Anaheim_net.tntp")
    elseif topology_id == "friedrichshain_center"
        return _load_tntp_graph("examples/data/friedrichshain-center_net.tntp")
    elseif topology_id == "berlin_mitte_center"
        return _load_tntp_graph("examples/data/berlin-mitte-center_net.tntp")
    elseif topology_id == "ema"
        return _load_tntp_graph("examples/data/EMA_net.tntp")
    elseif endswith(topology_id, ".tntp")
        isfile(topology_id) || throw(ArgumentError("TNTP network file '$topology_id' not found."))
        return _load_tntp_graph(topology_id)
    end
    throw(ArgumentError("Unsupported HNDP topology '$topology_id'. Use a named base network or the path of a TNTP network file."))
end

function _load_tntp_graph(file_path::String)
    edge_list, nnodes = parse_tntp_edges(file_path)
    graph = DiGraph(nnodes)
    for (i, j) in edge_list
        add_edge!(graph, i, j)
    end
    return graph
end

function _sample_edge_prices(
    graph::DiGraph,
    seed::Int,
    construction_cost_min::Int,
    construction_cost_max::Int,
)
    rng = MersenneTwister(seed)
    return Dict(
        (src(e), dst(e)) => rand(rng, construction_cost_min:construction_cost_max) for e in edges(graph)
    )
end

function _resolve_availability_budget(decision_arc_count::Int, spec::Dict{String,Any})
    if haskey(spec, "availability_budget_fraction") && haskey(spec, "availability_budget_count")
        throw(ArgumentError("Specify at most one of availability_budget_fraction and availability_budget_count in the instance spec."))
    end

    if haskey(spec, "availability_budget_count")
        count = Int(spec["availability_budget_count"])
        0 <= count <= decision_arc_count ||
            throw(ArgumentError("availability_budget_count must lie between 0 and $(decision_arc_count)."))
        fraction = decision_arc_count == 0 ? 0.0 : count / decision_arc_count
        return fraction, count
    end

    fraction = Float64(get(spec, "availability_budget_fraction", 1.0))
    0.0 <= fraction <= 1.0 ||
        throw(ArgumentError("availability_budget_fraction must lie in [0, 1]."))
    count = max(0, floor(Int, fraction * decision_arc_count))
    return fraction, count
end


function parse_tntp_edges(file_path::String)
    lines = readlines(file_path)
    node_line = findfirst(x -> occursin("<NUMBER OF NODES>", x), lines)
    isnothing(node_line) && throw(ArgumentError("Could not find <NUMBER OF NODES> in TNTP file $file_path"))
    nnodes = parse(Int, split(strip(lines[node_line]))[end])

    start_idx = findfirst(x -> occursin("<END OF METADATA>", x), lines)
    isnothing(start_idx) && throw(ArgumentError("Could not find <END OF METADATA> in TNTP file $file_path"))

    edges = Tuple{Int,Int}[]
    for line in lines[(start_idx + 1):end]
        stripped = strip(line)
        isempty(stripped) && continue
        startswith(stripped, "~") && continue
        tokens = split(stripped, r"\s+")
        length(tokens) < 2 && continue
        if occursin(r"^\d+$", tokens[1]) && occursin(r"^\d+$", tokens[2])
            push!(edges, (parse(Int, tokens[1]), parse(Int, tokens[2])))
        end
    end
    return edges, nnodes
end

function _validate_user_parameter_mode(user_parameter_mode::String)
    if user_parameter_mode != "shared" && user_parameter_mode != "per_user"
        throw(ArgumentError("Unsupported user_parameter_mode '$user_parameter_mode'. Supported values are 'shared' and 'per_user'."))
    end
end

function _random_arc_matrices(
    graph::DiGraph,
    seed::Int;
    max_cost::Int,
    max_risk::Int,
    max_weight::Int,
    negative_risk::Bool,
)
    rng = MersenneTwister(seed)
    n = nv(graph)
    rcost = _random_nonnegative_matrix(rng, n, max_cost)
    rrisk = _random_nonnegative_matrix(rng, n, max_risk)
    rweight = _random_nonnegative_matrix(rng, n, max_weight)

    negative_risk && (rrisk .*= -1)

    for (i, j) in Iterators.product(1:n, 1:n)
        if !has_edge(graph, i, j)
            rcost[i, j] = 0
            rrisk[i, j] = 0
            rweight[i, j] = 0
        end
    end

    return rcost, rrisk, rweight
end

function _random_nonnegative_matrix(rng, n::Int, max_value::Int)
    max_value >= 0 || throw(ArgumentError("Maximum matrix values must be nonnegative."))
    if max_value == 0
        return zeros(Int, n, n)
    end
    return rand(rng, 1:max_value, n, n)
end

function _sample_decision_arcs(graph::DiGraph, seed::Int, decision_arc_count::Int)
    all_arcs = Tuple{Int,Int}[(src(e), dst(e)) for e in edges(graph)]
    if decision_arc_count < 0 || decision_arc_count >= length(all_arcs)
        return all_arcs
    elseif decision_arc_count == 0
        return Tuple{Int,Int}[]
    end
    rng = MersenneTwister(seed + 50_000)
    perm = randperm(rng, length(all_arcs))
    return all_arcs[perm[1:decision_arc_count]]
end

function _reachable_destinations(graph::DiGraph, origin::Int)
    visited = falses(nv(graph))
    queue = [origin]
    visited[origin] = true
    head = 1
    while head <= length(queue)
        node = queue[head]
        head += 1
        for neigh in outneighbors(graph, node)
            if !visited[neigh]
                visited[neigh] = true
                push!(queue, neigh)
            end
        end
    end
    return [node for node in 1:nv(graph) if node != origin && visited[node]]
end

function _feasible_od_targets(graph::DiGraph)
    feasible = Dict{Int,Vector{Int}}()
    for origin in 1:nv(graph)
        dests = _reachable_destinations(graph, origin)
        isempty(dests) || (feasible[origin] = dests)
    end
    isempty(feasible) && throw(ArgumentError("The passed directed graph contains no feasible origin-destination pair with a directed path."))
    return feasible
end

function _sample_feasible_od_pair(rng, feasible_targets::Dict{Int,Vector{Int}})
    origins = collect(keys(feasible_targets))
    origin = rand(rng, origins)
    destination = rand(rng, feasible_targets[origin])
    return origin, destination
end

function _compute_weight_bound(minweights, origin, destination, length_slack, fallback_max_weight)
    if minweights === nothing || length_slack === nothing
        return nothing
    end
    length_slack = Float64(length_slack)
    0.0 <= length_slack <= 1.0 || throw(ArgumentError("length_slack must be in [0, 1]."))
    shortest_weight = minweights.dists[origin, destination]
    return ceil(Int, shortest_weight + length_slack * (fallback_max_weight - shortest_weight))
end

function _write_hndp_instance_json(path::String, generated_network::HNDPGeneratedNetwork)
    inst = generated_network.instance
    graph = inst.mygraph
    edge_records = Any[]
    for edge in edges(graph)
        arc = (src(edge), dst(edge))
        push!(edge_records, Dict(
            "source" => arc[1],
            "target" => arc[2],
            "decision_arc" => arc in Set(inst.edgeA),
            "construction_cost" => Float64(get(inst.edge_price, arc, 0.0)),
        ))
    end

    user_records = Any[]
    for user in inst.users
        arcs = Any[]
        for edge in edges(graph)
            arc = (src(edge), dst(edge))
            push!(arcs, Dict(
                "source" => arc[1],
                "target" => arc[2],
                "cost" => Float64(_edge_matrix_value(user.mcost, arc)),
                "risk" => Float64(_edge_matrix_value(user.mrisk, arc)),
                "weight" => Float64(_edge_matrix_value(user.mweight, arc)),
            ))
        end
        push!(user_records, Dict(
            "name" => string(user.uname),
            "origin" => Int(user.origin),
            "destination" => Int(user.destination),
            "weight_limit" => user.weighlimit,
            "has_weight" => !isnothing(user.mweight),
            "arcs" => arcs,
        ))
    end

    data = Dict(
        "format" => "JuBiC-HNDP-instance",
        # Older readers must reject grouped-decision instances rather than
        # silently dropping their additional constraints.
        "format_version" => 2,
        "instance_name" => generated_network.name,
        "metadata" => generated_network.metadata,
        "nodes" => collect(1:nv(graph)),
        "edges" => edge_records,
        "users" => user_records,
        "decision_groups" => isnothing(inst.decision_groups) ? nothing :
            [[[arc[1], arc[2]] for arc in group] for group in inst.decision_groups],
        "decision_budget" => inst.decision_budget,
    )
    open(path, "w") do io
        JSON.print(io, data, 2)
    end
end

function _write_hndp_users_json(path::String, generated_network::HNDPGeneratedNetwork)
    data = Dict(
        "instance_name" => generated_network.name,
        "users" => [
            Dict(
                "name" => string(user.uname),
                "origin" => user.origin,
                "destination" => user.destination,
                "weight_limit" => user.weighlimit,
            ) for user in generated_network.instance.users
        ],
    )
    open(path, "w") do io
        JSON.print(io, data, 2)
    end
end

function _write_hndp_gexf(path::String, generated_network::HNDPGeneratedNetwork)
    inst = generated_network.instance
    graph = inst.mygraph
    users = inst.users
    decision_arc_set = Set(inst.edgeA)
    node_attrs, edge_attrs = _gexf_attribute_specs(inst, users)

    open(path, "w") do io
        write(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
        write(io, "<gexf xmlns=\"http://www.gexf.net/1.2draft\" version=\"1.2\">\n")
        write(io, "  <meta lastmodifieddate=\"2026-04-13\">\n")
        write(io, "    <creator>JuBiC HNDP Network Generator</creator>\n")
        write(io, "    <description>" * _xml_escape(generated_network.name) * "</description>\n")
        write(io, "  </meta>\n")
        write(io, "  <graph mode=\"static\" defaultedgetype=\"directed\">\n")
        _write_gexf_attributes_block(io, "node", node_attrs)
        _write_gexf_attributes_block(io, "edge", edge_attrs)
        write(io, "    <nodes>\n")
        for node in vertices(graph)
            label = string(node)
            write(io, "      <node id=\"" * _xml_escape(string(node)) * "\" label=\"" * _xml_escape(label) * "\">\n")
            node_values = _node_attribute_values(node, inst, users)
            _write_gexf_attvalues(io, node_values, 8)
            write(io, "      </node>\n")
        end
        write(io, "    </nodes>\n")
        write(io, "    <edges>\n")
        for (edge_index, edge) in enumerate(edges(graph))
            src_node = src(edge)
            dst_node = dst(edge)
            write(
                io,
                "      <edge id=\"" * string(edge_index) * "\" source=\"" * string(src_node) * "\" target=\"" * string(dst_node) * "\">\n",
            )
            edge_values = _edge_attribute_values((src_node, dst_node), inst, users, decision_arc_set)
            _write_gexf_attvalues(io, edge_values, 8)
            write(io, "      </edge>\n")
        end
        write(io, "    </edges>\n")
        write(io, "  </graph>\n")
        write(io, "</gexf>\n")
    end
end

function _gexf_attribute_specs(inst::HNDPwC, users)
    node_attrs = [
        ("layer", "string"),
    ]
    edge_attrs = [
        ("decision_arc", "boolean"),
        ("construction_cost", "double"),
    ]
    for user in users
        uname = string(user.uname)
        push!(node_attrs, ("origin_" * uname, "boolean"))
        push!(node_attrs, ("destination_" * uname, "boolean"))
        push!(edge_attrs, ("cost_" * uname, "double"))
        push!(edge_attrs, ("risk_" * uname, "double"))
        push!(edge_attrs, ("weight_" * uname, "double"))
    end
    return node_attrs, edge_attrs
end

function _write_gexf_attributes_block(io, class_name::String, attrs)
    write(io, "    <attributes class=\"" * class_name * "\">\n")
    for (index, (title, attr_type)) in enumerate(attrs)
        write(
            io,
            "      <attribute id=\"" * string(index - 1) * "\" title=\"" * _xml_escape(title) * "\" type=\"" * attr_type * "\"/>\n",
        )
    end
    write(io, "    </attributes>\n")
end

function _write_gexf_attvalues(io, values, indent_spaces::Int)
    indent = " "^indent_spaces
    write(io, indent * "<attvalues>\n")
    for (attr_id, value) in values
        write(
            io,
            indent * "  <attvalue for=\"" * string(attr_id) * "\" value=\"" * _xml_escape(string(value)) * "\"/>\n",
        )
    end
    write(io, indent * "</attvalues>\n")
end

function _node_attribute_values(node, inst::HNDPwC, users)
    values = Vector{Tuple{Int,Any}}()
    push!(values, (0, _node_layer_label(node, inst)))
    attr_id = 1
    for user in users
        push!(values, (attr_id, node == user.origin))
        push!(values, (attr_id + 1, node == user.destination))
        attr_id += 2
    end
    return values
end

function _edge_attribute_values(edge::Tuple{Int,Int}, inst::HNDPwC, users, decision_arc_set)
    values = Vector{Tuple{Int,Any}}()
    push!(values, (0, edge in decision_arc_set))
    push!(values, (1, get(inst.edge_price, edge, 0)))
    attr_id = 2
    for user in users
        push!(values, (attr_id, _edge_matrix_value(user.mcost, edge)))
        push!(values, (attr_id + 1, _edge_matrix_value(user.mrisk, edge)))
        push!(values, (attr_id + 2, _edge_matrix_value(user.mweight, edge)))
        attr_id += 3
    end
    return values
end

function _edge_matrix_value(matrix, edge::Tuple{Int,Int})
    matrix === nothing && return 0
    return matrix[edge[1], edge[2]]
end

function _node_layer_label(node::Int, inst::HNDPwC)
    # layer graph: 2n nodes, decision arcs on the operator layer n+1, ..., 2n
    n2 = nv(inst.mygraph)
    layered = iseven(n2) && !isempty(inst.edgeA) && minimum(min(a[1], a[2]) for a in inst.edgeA) > n2 ÷ 2
    layered || return "base"
    return node <= n2 ÷ 2 ? "competitor" : "operator"
end

function _xml_escape(value::String)
    escaped = replace(value, "&" => "&amp;")
    escaped = replace(escaped, "<" => "&lt;")
    escaped = replace(escaped, ">" => "&gt;")
    escaped = replace(escaped, "\"" => "&quot;")
    escaped = replace(escaped, "'" => "&apos;")
    return escaped
end
