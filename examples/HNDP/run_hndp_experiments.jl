# Batch experiments on network design instances with the JuBiC Interface and
# `run_experiments`.
#
#   julia --project=. examples/HNDP/run_hndp_experiments.jl <config.json> <output_folder> [--dry-run]
#
# The configuration contains
#
# - the instances: either generated (`parameter_seeds` and `instances`, see
#   `generate_network_instance` in hndp_generator.jl) or saved
#   (`saved_instances`: a list of `instance.json` files),
# - the formulations: `"formulations": ["arc", "path"]` (default `["arc"]`) and
#   `"path_enumeration_time_limit"` (seconds, default 300),
# - the solvers, read with `solver_from_config`:
#   `"solvers": {"gbc": {"solver": "GBC", "time_limit": 600}, ...}`.
#
# Every model (instance and formulation) is solved with every solver. The
# results are written to <output_folder>/batch_summary.csv; running the script
# again resumes an interrupted batch. An instance is only generated when its
# runs start, so only one instance is in memory at a time. StrongDuality runs on
# the arc formulation of an instance with weight bounds are recorded as
# `OTHER_ERROR`, because the reformulation is not exact there.

using JuBiC, JSON, DataStructures

@isdefined(generate_network_instance) || include("hndp_generator.jl")
@isdefined(build_hndp_path_model) || include("hndp_path_model.jl")

"""
    hndp_model_factory(load, formulation; strong_duality = false, path_enumeration_time_limit = 300.0)

Model factory for `run_experiments`: `load()` returns the instance (an
`HNDPGeneratedNetwork`), and the factory returns the bilevel model of the given
formulation (`"arc"` or `"path"`) with the instance metadata. With
`strong_duality = true`, the arc model is built for `StrongDuality` (see
`build_hndp_model`).
"""
function hndp_model_factory(load, formulation::String; strong_duality::Bool=false, path_enumeration_time_limit=300.0)
    return function ()
        net = load()
        metadata = copy(net.metadata)
        metadata["formulation"] = formulation
        formulation == "arc" && return build_hndp_model(net.instance; strong_duality=strong_duality), metadata
        formulation == "path" || throw(ArgumentError("Unknown formulation $(formulation)."))
        model, info = build_hndp_path_model(net.instance; enumeration_time_limit=path_enumeration_time_limit)
        metadata["path_enumeration_time"] = info.enum_runtime
        metadata["paths"] = sum(values(info.path_counts); init=0)
        info.complete || error("The path enumeration exceeded $(path_enumeration_time_limit) seconds.")
        return model, metadata
    end
end

"""Instance loaders `name => () -> HNDPGeneratedNetwork` of a configuration."""
function hndp_instance_loaders(config::AbstractDict)
    if haskey(config, "saved_instances")
        files = config["saved_instances"]
        files = abspath.(String.(files isa AbstractString ? [files] : files))
        return [basename(dirname(file)) => () -> read_hndp_instance(file) for file in files]
    end
    specs = network_instance_specs(config)
    names = [generate_network_instance_name(spec) for spec in specs]
    return [name => () -> generate_network_instance(spec) for (name, spec) in zip(names, specs)]
end

function main(args)
    positional = filter(a -> !startswith(a, "--"), args)
    length(positional) == 2 || error("Usage: julia --project=. examples/HNDP/run_hndp_experiments.jl <config.json> <output_folder> [--dry-run]")
    config_file, folder = positional

    config = JSON.parsefile(config_file; dicttype=OrderedDict{String,Any})
    solvers = [name => solver_from_config(s) for (name, s) in config["solvers"]]
    formulations = String.(get(config, "formulations", ["arc"]))
    limit = Float64(get(config, "path_enumeration_time_limit", 300.0))
    loaders = hndp_instance_loaders(config)
    models(sd) = [
        "$(name)/$(formulation)" => hndp_model_factory(load, formulation; strong_duality=sd, path_enumeration_time_limit=limit)
        for (name, load) in loaders for formulation in formulations
    ]

    if "--dry-run" in args
        n = length(loaders) * length(formulations)
        println("$(n) models x $(length(solvers)) solvers = $(n * length(solvers)) runs")
        return nothing
    end
    for (name, solver) in solvers
        run_experiments(models(solver isa StrongDuality), [name => solver]; folder=folder)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
