# Batch experiments with the Interface: every model with every solver.

"""
    run_experiments(models, solvers; folder, resume = true, write_logs = false)

Solve every model with every solver and write one row per run to
`folder/batch_summary.csv`.

- `models`: vector of `name => factory`. A factory takes no arguments and
  returns a `JuBiCModel`, or a tuple `(model, metadata::AbstractDict)` whose
  entries are added to the row as `instance_<key>`. The factory is called once
  per run, so only one model is in memory at a time.
- `solvers`: vector of `name => solver`, where `solver` is an
  `AbstractJuBiCSolver` or a configuration dictionary for `solver_from_config`.
- `resume = true`: skip runs whose `experiment_id` (`"<model>/<solver>"`) is
  already in the summary. With `resume = false`, an existing summary is renamed
  to `batch_summary__previous_<timestamp>.csv`.
- `write_logs = false`: keep the output files of each run in
  `folder/runs/<model>/<solver>`. Otherwise, this folder is removed after the
  run. Solvers must be keyword-constructible (like the built-in solvers) for
  their output folder to be redirected.

The summary is rewritten atomically after every run, with backups
(`batch_summary.csv.bak`) and snapshots as in the other batch runners. A run
whose model factory or solver throws is recorded with status `OTHER_ERROR`.
Returns the summary as a `DataFrame`.
"""
function run_experiments(
    models::AbstractVector,
    solvers::AbstractVector;
    folder::AbstractString,
    resume::Bool = true,
    write_logs::Bool = false,
)
    model_list = _named_entries(models, "model")
    solver_list = [name => _experiment_solver(s) for (name, s) in _named_entries(solvers, "solver")]
    csv_path = _start_batch_summary!(folder; resume = resume)
    completed = resume ? _read_completed_batch_ids(csv_path) : Set{String}()

    for (model_name, factory) in model_list, (solver_name_, solver) in solver_list
        experiment_id = "$(model_name)/$(solver_name_)"
        experiment_id in completed && continue
        @info "Running experiment $(experiment_id)."
        run_folder = joinpath(folder, "runs", model_name, solver_name_)
        row = _run_experiment(factory, _with_output(solver, run_folder, write_logs))
        row["experiment_id"] = experiment_id
        row["model"] = model_name
        row["solver"] = solver_name_
        row["solver_type"] = solver_name(solver)
        for (key, value) in _solver_settings(solver)
            row["param_" * key] = value isa Union{Number,AbstractString,Nothing} ? value : string(value)
        end
        _append_batch_summary_csv!(csv_path, row)
        push!(completed, experiment_id)
        if !write_logs
            try
                rm(run_folder; recursive = true, force = true)
            catch err
                @warn "Could not remove the run folder $(run_folder): $(sprint(showerror, err))"
            end
        end
    end
    return isfile(csv_path) ? CSV.read(csv_path, DataFrames.DataFrame) : DataFrames.DataFrame()
end

function _named_entries(entries::AbstractVector, kind::String)
    named = Pair{String,Any}[]
    for (idx, entry) in enumerate(entries)
        entry isa Pair{<:AbstractString} || throw(ArgumentError(
            "Entry $(idx) of the $(kind)s must be a pair name => $(kind).",
        ))
        push!(named, String(entry.first) => entry.second)
    end
    names = first.(named)
    length(unique(names)) == length(names) || throw(ArgumentError("The $(kind) names must be unique."))
    return named
end

_experiment_solver(s::AbstractJuBiCSolver) = s
_experiment_solver(config::AbstractDict) = solver_from_config(config)
_experiment_solver(s) = throw(ArgumentError("A solver must be an AbstractJuBiCSolver or a configuration dictionary, got $(typeof(s))."))

# Copy of the solver whose output goes to `run_folder`. Solvers without an
# `output` field keep their own settings.
function _with_output(s::AbstractJuBiCSolver, run_folder::String, write_logs::Bool)
    hasfield(typeof(s), :output) || return s
    output = OutputOptions(
        folder = run_folder,
        format = s.output.format,
        debug = s.output.debug,
        write_logs = write_logs,
    )
    fields = Dict{Symbol,Any}(f => getfield(s, f) for f in fieldnames(typeof(s)))
    fields[:output] = output
    return typeof(s)(; fields...)
end

function _solver_settings(s::AbstractJuBiCSolver)
    settings = Pair{String,Any}[]
    for f in fieldnames(typeof(s))
        f in (:mip, :output) && continue
        push!(settings, String(f) => getfield(s, f))
    end
    return settings
end

function _run_experiment(factory, solver::AbstractJuBiCSolver)
    row = Dict{String,Any}()
    model = nothing
    try
        built = factory()
        if built isa Tuple && length(built) == 2 && built[2] isa AbstractDict
            model = built[1]
            for (key, value) in built[2]
                row["instance_" * String(key)] = _csv_safe_value(value)
            end
        else
            model = built
        end
        model isa JuBiCModel || throw(ArgumentError("A model factory must return a JuBiCModel, got $(typeof(model))."))
    catch err
        @error "Building the model failed: $(sprint(showerror, err))"
        row["status"] = string(MOI.OTHER_ERROR)
        row["error"] = sprint(showerror, err)
        return row
    end

    r = JuMP.optimize!(model, solver)
    row["status"] = string(r.status)
    row["objective_value"] = r.objective_value
    row["error"] = r.error
    for (key, value) in r.stats.data
        row[String(key)] = _csv_safe_value(value)
    end
    return row
end
