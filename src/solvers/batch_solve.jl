using JSON

"""
    solve_instance!(instance_factory::Function, config_path::AbstractString, experiment_name::AbstractString)

Load an experiment configuration from `config_path`, build a fresh instance using
`instance_factory`, and solve the named experiment.
"""
function solve_instance!(
    instance_factory::Function,
    config_path::AbstractString,
    experiment_name::AbstractString,
)
    config = _read_batch_config(config_path)
    experiment = _get_named_experiment(config, experiment_name)
    return _solve_experiment(instance_factory, config, experiment)
end

"""
    solve_batch!(instance_factory::Function, config_path::AbstractString)

Load the batch configuration from `config_path` and execute all configured
experiments sequentially. A fresh instance is generated for every experiment by
calling `instance_factory()`.
"""
function solve_batch!(instance_factory::Function, config_path::AbstractString)
    config = _read_batch_config(config_path)
    csv_path = _start_batch_summary!(config["output_folder_path"]; resume=false)
    results = Dict{String,RunStats}()
    for experiment in config["experiments"]
        name = experiment["name"]
        stats, aggregate_row = _solve_experiment(instance_factory, config, experiment)
        results[name] = stats
        aggregate_row["experiment_id"] = name
        _append_batch_summary_csv!(csv_path, aggregate_row)
    end
    return results
end

"""
    solve_batch!(instance_factories::AbstractVector, config_path::AbstractString)

Load the batch configuration from `config_path` and execute all configured
experiments sequentially for every passed instance factory. The full cartesian
product of instances and experiments is evaluated. Each factory is called only
for the run that is currently executed, so only one instance is alive at a time.
"""
function solve_batch!(instance_factories::AbstractVector, config_path::AbstractString)
    config = _read_batch_config(config_path)
    normalized_factories = _normalize_instance_factories(instance_factories)
    csv_path = _start_batch_summary!(config["output_folder_path"]; resume=false)
    results = Dict{String,Dict{String,RunStats}}()
    for (instance_name, instance_factory) in normalized_factories
        instance_results = Dict{String,RunStats}()
        for experiment in config["experiments"]
            if !_experiment_matches_instance(experiment, instance_name)
                continue
            end
            experiment_name = experiment["name"]
            stats, aggregate_row = _solve_experiment(
                instance_factory,
                config,
                experiment;
                instance_name=instance_name,
            )
            instance_results[experiment_name] = stats
            aggregate_row["experiment_id"] = "$(instance_name)/$(experiment_name)"
            _append_batch_summary_csv!(csv_path, aggregate_row)
        end
        results[instance_name] = instance_results
    end
    return results
end

"""
Return the path of `batch_summary.csv` in `output_folder_path`. Unless `resume`
is set, an existing summary from an earlier batch is renamed to
`batch_summary__previous_<timestamp>.csv`, so that the new batch starts with an
empty summary. Rows are then appended after every run.
"""
function _start_batch_summary!(output_folder_path::AbstractString; resume::Bool)
    mkpath(output_folder_path)
    csv_path = joinpath(output_folder_path, "batch_summary.csv")
    if !resume && isfile(csv_path)
        stem, ext = splitext(csv_path)
        previous = "$(stem)__previous_$(Dates.format(Dates.now(), "yyyymmdd_HHMMSS"))$(ext)"
        mv(csv_path, previous; force=true)
        rm(csv_path * ".bak"; force=true)
        @info "Moved the summary of an earlier batch to $(previous)."
    end
    return csv_path
end

function _solve_experiment(
    instance_factory::Function,
    config::Dict{String,Any},
    experiment::Dict{String,Any};
    instance_name::Union{Nothing,String}=nothing,
)
    resolved = _merge_common_and_experiment(config, experiment)
    experiment_output_path = isnothing(instance_name) ?
        joinpath(config["output_folder_path"], experiment["name"]) :
        joinpath(config["output_folder_path"], experiment["name"], instance_name)
    mkpath(experiment_output_path)
    resolved["output_folder_path"] = experiment_output_path
    if !isnothing(instance_name)
        resolved["instance_name"] = instance_name
    end

    instance, instance_metadata = _materialize_instance(instance_factory)
    solver_name = _infer_solver_name(instance)
    resolved["solver"] = solver_name
    _write_resolved_experiment_config(experiment_output_path, resolved)

    params = _build_solver_params(solver_name, resolved)
    stats = solve_instance!(instance, params)
    aggregate_row = _build_aggregate_row(stats, resolved, instance_metadata)
    return stats, aggregate_row
end

function _read_batch_config(config_path::AbstractString)
    config = JSON.parsefile(config_path)
    isa(config, Dict{String,Any}) || error("The batch configuration at $(config_path) must be a JSON object.")

    if !haskey(config, "output_folder_path")
        error("The batch configuration at $(config_path) must define 'output_folder_path'.")
    end
    if !haskey(config, "experiments")
        error("The batch configuration at $(config_path) must define 'experiments'.")
    end

    common = get(config, "common", Dict{String,Any}())
    isa(common, Dict{String,Any}) || error("The 'common' entry in $(config_path) must be a JSON object.")
    if haskey(common, "solver")
        @warn "Ignoring the JuBiC solver setting in the common batch configuration. The JuBiC solver is inferred from the generated instance."
        delete!(common, "solver")
    end

    experiments = config["experiments"]
    isa(experiments, Vector) || error("The 'experiments' entry in $(config_path) must be a JSON array.")
    length(experiments) > 0 || error("The batch configuration at $(config_path) does not contain any experiments.")

    names = Set{String}()
    normalized_experiments = Dict{String,Any}[]
    for (idx, experiment_raw) in enumerate(experiments)
        isa(experiment_raw, Dict{String,Any}) || error("Experiment $(idx) in $(config_path) must be a JSON object.")
        experiment = experiment_raw
        if !haskey(experiment, "name")
            error("Experiment $(idx) in $(config_path) is missing the required field 'name'.")
        end
        name = String(experiment["name"])
        if name in names
            error("The batch configuration at $(config_path) defines the experiment name '$(name)' multiple times.")
        end
        if haskey(experiment, "solver")
            @warn "Ignoring the JuBiC solver setting for experiment $(name). The JuBiC solver is inferred from the generated instance."
            delete!(experiment, "solver")
        end
        push!(names, name)
        push!(normalized_experiments, experiment)
    end

    return Dict(
        "output_folder_path" => String(config["output_folder_path"]),
        "common" => common,
        "experiments" => normalized_experiments,
    )
end

function _experiment_matches_instance(experiment::Dict{String,Any}, instance_name::String)
    if !haskey(experiment, "instance_name")
        return true
    end
    return String(experiment["instance_name"]) == instance_name
end

function _normalize_instance_factories(instance_factories::AbstractVector)
    normalized = Pair{String,Function}[]
    for (idx, instance_factory) in enumerate(instance_factories)
        if instance_factory isa Pair{<:AbstractString,<:Function}
            push!(normalized, String(instance_factory.first) => instance_factory.second)
        elseif instance_factory isa Function
            push!(normalized, "instance_$(idx)" => instance_factory)
        else
            error("Instance factory entry $(idx) must be either a Function or a Pair{String, Function}.")
        end
    end

    names = Set{String}()
    for (name, _) in normalized
        if name in names
            error("The list of instance factories defines the instance name '$(name)' multiple times.")
        end
        push!(names, name)
    end
    return normalized
end

function _get_named_experiment(config::Dict{String,Any}, experiment_name::AbstractString)
    for experiment in config["experiments"]
        if experiment["name"] == experiment_name
            return experiment
        end
    end
    error("The batch configuration does not define an experiment named '$(experiment_name)'.")
end

function _merge_common_and_experiment(config::Dict{String,Any}, experiment::Dict{String,Any})
    resolved = deepcopy(config["common"])
    for (key, value) in experiment
        resolved[key] = value
    end
    return resolved
end

function _write_resolved_experiment_config(output_folder_path::AbstractString, resolved::Dict{String,Any})
    config_path = joinpath(output_folder_path, "resolved_experiment.json")
    open(config_path, "w") do io
        write(io, JSON.json(resolved, 2))
    end
end

function _materialize_instance(instance_factory::Function)
    instance_data = instance_factory()
    if instance_data isa Instance
        return instance_data, Dict{String,Any}()
    elseif instance_data isa Tuple && length(instance_data) == 2
        instance = instance_data[1]
        metadata = instance_data[2]
        instance isa Instance || error("An instance factory returning a tuple must return (instance::Instance, metadata::Dict-like).")
        metadata isa AbstractDict || error("An instance factory returning a tuple must return (instance::Instance, metadata::Dict-like).")
        return instance, _string_key_dict(metadata)
    elseif instance_data isa Pair
        instance = instance_data.first
        metadata = instance_data.second
        instance isa Instance || error("An instance factory returning a Pair must return instance => metadata.")
        metadata isa AbstractDict || error("An instance factory returning a Pair must return instance => metadata.")
        return instance, _string_key_dict(metadata)
    end
    error("An instance factory must return either an Instance or (Instance, metadata::Dict-like).")
end

function _build_aggregate_row(
    stats::RunStats,
    resolved::Dict{String,Any},
    instance_metadata::AbstractDict{String,<:Any},
)
    row = Dict{String,Any}()
    for (key, value) in _filtered_config_entries(resolved)
        row[key] = _csv_safe_value(value)
    end
    for (key, value) in instance_metadata
        row["instance_" * key] = _csv_safe_value(value)
    end
    for (key, value) in stats.data
        row[key] = _csv_safe_value(value)
    end
    return row
end

function _filtered_config_entries(resolved::Dict{String,Any})
    excluded = Set([
        "output_folder_path",
    ])
    entries = Pair{String,Any}[]
    for (key, value) in resolved
        if key in excluded
            continue
        end
        push!(entries, String(key) => value)
    end
    return sort(entries; by=first)
end

function _write_batch_summary_csv(output_folder_path::AbstractString, rows::Vector{Dict{String,Any}})
    isempty(rows) && return nothing

    all_keys = Set{String}()
    for row in rows
        union!(all_keys, keys(row))
    end
    sorted_keys = sort(collect(all_keys))

    df = DataFrames.DataFrame()
    for key in sorted_keys
        df[!, key] = [get(row, key, "") for row in rows]
    end

    _atomic_write_batch_summary_csv(joinpath(output_folder_path, "batch_summary.csv"), df)
    return nothing
end

function _append_batch_summary_csv!(csv_path::AbstractString, row::Dict{String,Any})
    mkpath(dirname(csv_path))

    if !isfile(csv_path)
        keys_sorted = sort(collect(keys(row)))
        df = DataFrames.DataFrame()
        for key in keys_sorted
            value = get(row, key, "")
            df[!, key] = [isnothing(value) ? missing : value]
        end
        _atomic_write_batch_summary_csv(
            csv_path,
            df;
            transform=(col, val) -> isnothing(val) ? missing : val,
        )
        return nothing
    end

    existing = CSV.read(csv_path, DataFrames.DataFrame)
    existing_names = String.(names(existing))
    row_keys = sort(collect(keys(row)))
    all_keys = sort(union(existing_names, row_keys))

    for key in all_keys
        if !(key in existing_names)
            existing[!, key] = fill(missing, nrow(existing))
        end
    end
    select!(existing, all_keys)

    new_row = DataFrames.DataFrame()
    for key in all_keys
        value = get(row, key, missing)
        new_row[!, key] = [isnothing(value) ? missing : value]
    end

    combined = vcat(existing, new_row; cols=:union)
    _atomic_write_batch_summary_csv(
        csv_path,
        combined;
        transform=(col, val) -> isnothing(val) ? missing : val,
    )
    return nothing
end

function _atomic_write_batch_summary_csv(
    csv_path::AbstractString,
    df::DataFrames.AbstractDataFrame;
    kwargs...,
)
    dir = dirname(csv_path)
    mkpath(dir)

    tmp_path = csv_path * ".tmp"
    backup_path = csv_path * ".bak"

    try
        if isfile(tmp_path)
            rm(tmp_path; force=true)
        end

        CSV.write(
            tmp_path,
            df;
            append=false,
            writeheader=true,
            kwargs...,
        )

        _maybe_refresh_batch_summary_backup!(csv_path, backup_path)

        mv(tmp_path, csv_path; force=true)
        _maybe_write_batch_summary_snapshot!(csv_path)
    catch err
        if isfile(tmp_path)
            try
                rm(tmp_path; force=true, allow_delayed_delete=true)
            catch
            end
        end
        rethrow(err)
    end
    return nothing
end

const _BATCH_SUMMARY_BACKUP_REFRESH_SECONDS = 3600.0
const _BATCH_SUMMARY_IMMUTABLE_SNAPSHOT_SECONDS = 24 * 3600.0

function _maybe_refresh_batch_summary_backup!(csv_path::AbstractString, backup_path::AbstractString)
    if !isfile(csv_path)
        return nothing
    end

    if !_batch_summary_backup_due(backup_path)
        return nothing
    end

    try
        _copy_file_manual(csv_path, backup_path)
    catch err
        @warn "Could not refresh batch summary backup $(backup_path). Continuing without updating the backup. Error: $(sprint(showerror, err))"
    end
    return nothing
end

function _maybe_write_batch_summary_snapshot!(csv_path::AbstractString)
    if !isfile(csv_path)
        return nothing
    end

    if !_batch_summary_snapshot_due(csv_path)
        return nothing
    end

    snapshot_path = _new_batch_summary_snapshot_path(csv_path)
    try
        _copy_file_manual(csv_path, snapshot_path)
    catch err
        @warn "Could not write immutable batch summary snapshot $(snapshot_path). Continuing without updating the snapshot history. Error: $(sprint(showerror, err))"
    end
    return nothing
end

function _batch_summary_backup_due(backup_path::AbstractString)
    if !isfile(backup_path)
        return true
    end

    age_seconds = time() - mtime(backup_path)
    return age_seconds >= _BATCH_SUMMARY_BACKUP_REFRESH_SECONDS
end

function _batch_summary_snapshot_due(csv_path::AbstractString)
    latest_snapshot = _latest_batch_summary_snapshot(csv_path)
    if isnothing(latest_snapshot)
        return true
    end

    age_seconds = time() - mtime(latest_snapshot)
    return age_seconds >= _BATCH_SUMMARY_IMMUTABLE_SNAPSHOT_SECONDS
end

function _latest_batch_summary_snapshot(csv_path::AbstractString)
    dir = dirname(csv_path)
    prefix = _batch_summary_snapshot_prefix(basename(csv_path))
    candidates = String[]

    for entry in readdir(dir; join=true)
        if isfile(entry) && startswith(basename(entry), prefix)
            push!(candidates, entry)
        end
    end

    isempty(candidates) && return nothing
    return candidates[argmax(mtime.(candidates))]
end

function _new_batch_summary_snapshot_path(csv_path::AbstractString)
    dir = dirname(csv_path)
    stem, ext = splitext(basename(csv_path))
    timestamp = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
    return joinpath(dir, "$(stem)__snapshot_$(timestamp)$(ext)")
end

function _batch_summary_snapshot_prefix(base::AbstractString)
    stem, _ = splitext(String(base))
    return "$(stem)__snapshot_"
end

function _copy_file_manual(src::AbstractString, dst::AbstractString)
    tmp_dst = String(dst) * ".tmpcopy"
    if isfile(tmp_dst)
        rm(tmp_dst; force=true)
    end

    open(src, "r") do in_io
        open(tmp_dst, "w") do out_io
            write(out_io, read(in_io))
        end
    end

    mv(tmp_dst, dst; force=true)
    return nothing
end

function _read_completed_batch_ids(csv_path::AbstractString; id_column::String="experiment_id")
    if !isfile(csv_path)
        return Set{String}()
    end

    df = CSV.read(csv_path, DataFrames.DataFrame)
    if !(id_column in names(df))
        return Set{String}()
    end
    return Set(String(id) for id in df[!, id_column] if !ismissing(id))
end

function _string_key_dict(dict::AbstractDict)
    return Dict(String(key) => value for (key, value) in dict)
end

function _csv_safe_value(value)
    if value isa Number || value isa AbstractString || value isa Bool || isnothing(value)
        return value
    end
    return JSON.json(value)
end

function _infer_solver_name(instance::Instance)
    if instance.master isa Master
        return "GBC"
    elseif instance.master isa BlCMaster
        return "BLC"
    elseif instance.master isa BlCLagMaster
        return "BlCLag"
    elseif instance.master isa MIPMaster
        return "MIP"
    elseif instance.master isa MibSMaster
        return "MibS"
    end
    error("Could not infer a JuBiC solver for instance master type $(typeof(instance.master)).")
end

function _build_solver_params(solver_name::AbstractString, config::Dict{String,Any})
    debbug_out = _get_bool(config, "debbug_out", false)
    output_folder_path = _required_string(config, "output_folder_path")
    enable_output_logs = _get_bool(config, "enable_output_logs", true)

    if solver_name == "GBC"
        wrapper = _build_mip_solver_wrapper(config)
        file_format_output = _get_string(config, "file_format_output", "lp")
        runtime = _get_number(config, "runtime", 3600)
        seed = _get_int(config, "seed", 42)
        threads_master = _get_int(config, "threads_master", 8)
        threads_sub_con = _get_int(config, "threads_sub_con", 8)
        parallel_subsolvers = _get_int(config, "parallel_subsolvers", 1)
        parallel_separation = _get_bool(config, "parallel_separation", true)
        pareto = _parse_pareto_cut(get(config, "pareto", "OPT"))
        warmstart = _get_bool(config, "warmstart", true)
        bigMwithLC = _get_bool(config, "bigMwithLC", false)
        trim_coeff = _get_bool(config, "trim_coeff", false)
        integer_obj = _get_bool(config, "integer_obj", false)
        infinity_num = _get_number(config, "infinity_num", 1e9)
        connector_s_bound = get(config, "connector_s_bound", nothing)
        if connector_s_bound isa Number
            connector_s_bound = Float64(connector_s_bound)
        elseif !isnothing(connector_s_bound)
            error("connector_s_bound must be numeric or null")
        end
        g_round_digit = _get_int(config, "g_round_digit", 0)
        param = GBCparam(
            wrapper,
            debbug_out,
            output_folder_path,
            file_format_output,
            RunStats(),
            runtime,
            seed,
            threads_master,
            threads_sub_con,
            parallel_separation,
            pareto,
            warmstart,
            bigMwithLC,
            trim_coeff,
            infinity_num,
            g_round_digit,
            integer_obj,
            connector_s_bound=connector_s_bound,
            parallel_subsolvers=parallel_subsolvers,
            connector=Symbol(_get_string(config, "connector", "dual")),
            combinatorial_cover=Symbol(_get_string(config, "combinatorial_cover", "incremental")),
        )
        new_stat!(param.stats, "enable_output_logs", enable_output_logs)
        new_stat!(param.stats, "branching_rule", _get_string(config, "branching_rule", "default"))
        return param
    elseif solver_name == "BLC"
        wrapper = _build_mip_solver_wrapper(config)
        file_format_output = _get_string(config, "file_format_output", "lp")
        runtime = _get_number(config, "runtime", 3600)
        seed = _get_int(config, "seed", 42)
        threads_master = _get_int(config, "threads_master", 8)
        threads_sub_con = _get_int(config, "threads_sub_con", 8)
        parallel_subsolvers = _get_int(config, "parallel_subsolvers", 1)
        parallel_separation = _get_bool(config, "parallel_separation", true)
        integer_obj = _get_bool(config, "integer_obj", false)
        param = BLCparam(
            wrapper,
            debbug_out,
            output_folder_path,
            file_format_output,
            RunStats(),
            runtime,
            seed,
            threads_master,
            threads_sub_con,
            parallel_separation,
            integer_obj,
            parallel_subsolvers,
        )
        new_stat!(param.stats, "enable_output_logs", enable_output_logs)
        new_stat!(param.stats, "branching_rule", _get_string(config, "branching_rule", "default"))
        return param
    elseif solver_name == "BlCLag"
        wrapper = _build_mip_solver_wrapper(config)
        file_format_output = _get_string(config, "file_format_output", "lp")
        runtime = _get_number(config, "runtime", 3600)
        seed = _get_int(config, "seed", 42)
        threads_master = _get_int(config, "threads_master", 8)
        threads_sub_con = _get_int(config, "threads_sub_con", 8)
        parallel_subsolvers = _get_int(config, "parallel_subsolvers", 1)
        parallel_separation = _get_bool(config, "parallel_separation", false)
        pareto = _parse_pareto_cut(get(config, "pareto", "OPT"))
        warmstart = _get_bool(config, "warmstart", true)
        infinity_num = _get_number(config, "infinity_num", 1e9)
        param = BlCLagparam(
            wrapper,
            debbug_out,
            output_folder_path,
            file_format_output,
            RunStats(),
            runtime,
            seed,
            threads_master,
            threads_sub_con,
            parallel_separation,
            pareto,
            warmstart,
            infinity_num,
            parallel_subsolvers=parallel_subsolvers,
        )
        new_stat!(param.stats, "enable_output_logs", enable_output_logs)
        new_stat!(param.stats, "branching_rule", _get_string(config, "branching_rule", "default"))
        return param
    elseif solver_name == "MIP"
        wrapper = _build_mip_solver_wrapper(config)
        file_format_output = _get_string(config, "file_format_output", "lp")
        runtime = _get_number(config, "runtime", 3600)
        seed = _get_int(config, "seed", 42)
        threads_master = _get_int(config, "threads_master", 8)
        param = MIPparam(
            wrapper,
            debbug_out,
            output_folder_path,
            file_format_output,
            RunStats(),
            runtime,
            seed,
            threads_master,
        )
        new_stat!(param.stats, "enable_output_logs", enable_output_logs)
        return param
    elseif solver_name == "MibS"
        runtime = _get_number(config, "runtime", 3600)
        param = MibSparam(debbug_out, output_folder_path, runtime, RunStats())
        new_stat!(param.stats, "enable_output_logs", enable_output_logs)
        return param
    end

    error("Unsupported inferred JuBiC solver '$(solver_name)'.")
end

function _build_mip_solver_wrapper(config::Dict{String,Any})
    mip_solver = _required_string(config, "mip_solver")
    if mip_solver == "Gurobi"
        return GurobiSolver()
    end
    error("Unsupported MIP solver '$(mip_solver)' in experiment configuration.")
end

function _parse_pareto_cut(value)
    value_str = String(value)
    if value_str == "None" || value_str == "PARETO_NONE"
        return PARETO_NONE
    elseif value_str == "OPT" || value_str == "PARETO_OPTIMALITY_ONLY"
        return PARETO_OPTIMALITY_ONLY
    elseif value_str == "Both" || value_str == "PARETO_OPTIMALITY_AND_FEASIBILITY"
        return PARETO_OPTIMALITY_AND_FEASIBILITY
    elseif value_str == "Core" || value_str == "PARETO_CORE_POINT"
        return PARETO_CORE_POINT
    end
    error("Unsupported pareto setting '$(value_str)' in experiment configuration.")
end

function _required_string(config::Dict{String,Any}, key::String)
    haskey(config, key) || error("The experiment configuration is missing the required field '$(key)'.")
    return String(config[key])
end

function _get_string(config::Dict{String,Any}, key::String, default::AbstractString)
    return haskey(config, key) ? String(config[key]) : String(default)
end

function _get_bool(config::Dict{String,Any}, key::String, default::Bool)
    return haskey(config, key) ? Bool(config[key]) : default
end

function _get_int(config::Dict{String,Any}, key::String, default::Integer)
    return haskey(config, key) ? Int(config[key]) : Int(default)
end

function _get_number(config::Dict{String,Any}, key::String, default::Number)
    return haskey(config, key) ? config[key] : default
end
