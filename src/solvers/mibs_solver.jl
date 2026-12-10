# A wrapper for the MibS solver
using BilevelJuMP, MibS_jll
import MathOptInterface as MOI

function _set_stat!(stats::RunStats, name::String, value::Any)
    stats.data[name] = value
end

function solve_with_MibS!(inst::Instance, param::MibSparam)
    model = inst.master.model

    @debug "starting setup of the MibS solver."
    new_stat!(param.stats, "Solver", "MibSSolver")
    _set_stat!(param.stats, "MibSStatus", "Started")
    _set_stat!(param.stats, "time_limit", param.runtime)
    _set_stat!(param.stats, "MibSExecution", "JuBiCParamFileRunner")

    try
        @info model
    catch
        @debug "Could not print BilevelJuMP model for current MiBS instance to debug file."
    end

    try
        @debug "Finished model construction. Now proceeding to optimization process with MibS solver."
        solution = _solve_with_MibS_param_file_runner(model, param)

        status = solution.status
        objective = solution.objective

        if status
            _set_stat!(param.stats, "MibSStatus", "Optimal")
            new_stat!(param.stats, "Opt", objective)
        else
            _set_stat!(param.stats, "MibSStatus", "NoOptimalSolution")
            @warn "The MibS solver did not find an optimal solution."
        end

        process_mibs_log_text!(param.stats, solution.log_output)
    catch e
        error_message = sprint(showerror, e)
        if occursin("MiBS exceeded the JuBiC wall-clock limit", error_message)
            _set_stat!(param.stats, "MibSStatus", "Timeout")
        else
            _set_stat!(param.stats, "MibSStatus", "Error")
        end
        _set_stat!(param.stats, "Error", error_message)
        @error "An error occurred while solving with MibS: $error_message"
    end
end

function _solve_with_MibS_param_file_runner(model::BilevelJuMP.BilevelModel, param::MibSparam)
    orig_path = pwd()
    scratch_root = joinpath(output_file_path(param), "_tmp_mibs_runner")
    path = scoped_local_tempdir(scratch_root; prefix="mibs_runner")
    try
        mps_filename = joinpath(path, "model.mps")
        aux_filename = joinpath(path, "model.aux")
        par_filename = joinpath(path, "mibs.par")
        output_filename = joinpath(path, "mibs_output.txt")
        error_filename = joinpath(path, "mibs_errors.txt")

        _validate_mibs_model_is_mip_mip(model)
        new_model, variables, objective, constraints, sense =
            BilevelJuMP._build_single_model(model, true)
        # MibS prints the solution by column name, and BilevelJuMP's parser reads
        # `x[i]` / `y[j]` as the 0-based upper / lower index in column order. User
        # names such as `x[1]` would be misread, so the columns are renamed.
        sort!(variables; by = v -> v.value)
        lower_set = Set(variables)
        n_upper, n_lower = 0, 0
        for v in MOI.get(new_model, MOI.ListOfVariableIndices())
            if v in lower_set
                MOI.set(new_model, MOI.VariableName(), v, "y[$(n_lower)]"); n_lower += 1
            else
                MOI.set(new_model, MOI.VariableName(), v, "x[$(n_upper)]"); n_upper += 1
            end
        end

        MOI.write_to_file(new_model, mps_filename)
        _write_mibs_aux_file(
            new_model,
            variables,
            objective,
            constraints,
            sense,
            aux_filename,
        )
        _write_mibs_parameter_file!(par_filename, mps_filename, aux_filename, param)

        output, err = _call_mibs_with_param_file(
            par_filename,
            output_filename,
            error_filename,
            param.runtime,
        )

        _copy_mibs_run_files!(path, output_file_path(param))

        if length(err) > 0
            error(
                "MibS returned:\n\n" *
                "$err\n\n" *
                "JuBiC kept the exported MiBS files in $(output_file_path(param)).",
            )
        end
        if length(output) == 0
            error("MibS failed to return")
        end

        parsed = BilevelJuMP._parse_output(output, new_model, variables)
        return (
            status = parsed.status,
            objective = parsed.objective,
            nonzero_upper = parsed.nonzero_upper,
            nonzero_lower = parsed.nonzero_lower,
            all_upper = parsed.all_upper,
            all_lower = parsed.all_lower,
            all_var = parsed.all_var,
            log_output = output,
            working_directory = orig_path,
        )
    finally
        rm(path; force=true, recursive=true)
    end
end

"""
    _mps_row_index(model::MOI.FileFormats.MPS.Model) -> Dict

0-based row index of every linear constraint in the MPS file that
MathOptInterface writes for `model`: first all `<=` rows, then `>=`, `==` and
interval rows. BilevelJuMP 0.6 numbers `>=` rows before `<=` rows, which marks
the wrong rows as lower-level rows when a model has both.
"""
function _mps_row_index(model::MOI.FileFormats.MPS.Model)
    index = Dict{MOI.ConstraintIndex,Int}()
    for S in (MOI.LessThan{Float64}, MOI.GreaterThan{Float64}, MOI.EqualTo{Float64}, MOI.Interval{Float64})
        for ci in MOI.get(model, MOI.ListOfConstraintIndices{MOI.ScalarAffineFunction{Float64},S}())
            index[ci] = length(index)
        end
    end
    return index
end

"""
Write the MibS auxiliary file of `new_model` (as `BilevelJuMP._write_auxillary_file`,
with the row numbering of `_mps_row_index`).
"""
function _write_mibs_aux_file(
    new_model::MOI.FileFormats.MPS.Model,
    lower_variables::Vector{MOI.VariableIndex},
    lower_objective::MOI.ScalarAffineFunction,
    lower_constraints::Vector{MOI.ConstraintIndex},
    lower_sense::MOI.OptimizationSense,
    aux_filename::String,
)
    rows = _mps_row_index(new_model)
    cols = Dict(x => i - 1 for (i, x) in enumerate(MOI.get(new_model, MOI.ListOfVariableIndices())))
    obj_coefficients = Dict{MOI.VariableIndex,Float64}(x => 0.0 for x in lower_variables)
    for term in lower_objective.terms
        haskey(obj_coefficients, term.variable) && (obj_coefficients[term.variable] += term.coefficient)
    end
    open(aux_filename, "w") do io
        println(io, "N $(length(lower_variables))")
        println(io, "M $(length(lower_constraints))")
        foreach(x -> println(io, "LC $(cols[x])"), lower_variables)
        foreach(c -> println(io, "LR $(rows[c])"), lower_constraints)
        foreach(x -> println(io, "LO $(obj_coefficients[x])"), lower_variables)
        println(io, "OS ", lower_sense == MOI.MAX_SENSE ? -1 : 1)
    end
    return nothing
end

function _validate_mibs_model_is_mip_mip(model::BilevelJuMP.BilevelModel)
    non_mip_variables = String[]
    for var in all_variables(model)
        if !(JuMP.is_binary(var) || JuMP.is_integer(var))
            push!(non_mip_variables, JuMP.name(var))
        end
    end

    if !isempty(non_mip_variables)
        shown_vars = join(first(sort(non_mip_variables), min(8, length(non_mip_variables))), ", ")
        suffix = length(non_mip_variables) > 8 ? ", ..." : ""
        error(
            "MiBS currently supports only MIP-MIP models. JuBiC detected $(length(non_mip_variables)) non-integer variable(s) before exporting the model. " *
            "Examples: $(shown_vars)$(suffix). " *
            "Please ensure that all upper- and lower-level variables are binary or integer before calling MiBS.",
        )
    end

    return nothing
end

function _write_mibs_parameter_file!(
    filename::String,
    mps_filename::String,
    aux_filename::String,
    param::MibSparam,
)
    open(filename, "w") do io
        println(io, "Alps_instance ", mps_filename)
        println(io, "MibS_auxiliaryInfoFile ", aux_filename)
        println(io, "Alps_timeLimit ", param.runtime)
    end
    return nothing
end

function _call_mibs_with_param_file(
    par_filename::String,
    output_filename::String,
    error_filename::String,
    runtime_limit::Real,
)
    run_error = ""
    proc = nothing
    try
        MibS_jll.mibs() do exe
            open(output_filename, "w") do stdout_io
                open(error_filename, "w") do stderr_io
                    proc = run(
                        pipeline(
                            `$(exe) -param $(par_filename)`;
                            stdout = stdout_io,
                            stderr = stderr_io,
                        );
                        wait = false,
                    )

                    deadline = time() + max(0.0, Float64(runtime_limit)) + 5.0
                    while !process_exited(proc)
                        if time() >= deadline
                            kill(proc)
                            try
                                wait(proc)
                            catch
                            end
                            run_error = "MiBS exceeded the JuBiC wall-clock limit of $(runtime_limit) seconds and was terminated by the wrapper."
                            break
                        end
                        sleep(0.2)
                    end

                    if isempty(run_error)
                        wait(proc)
                    end
                end
            end
        end
    catch e
        run_error = sprint(showerror, e)
    end

    output = isfile(output_filename) ? read(output_filename, String) : ""
    err = isfile(error_filename) ? read(error_filename, String) : ""
    if length(err) == 0 && length(run_error) > 0
        err = run_error
    end
    if isempty(err) && !isnothing(proc) && process_exited(proc) && !success(proc)
        err = "MiBS exited with a non-zero status."
    end
    return output, err
end

function _copy_mibs_run_files!(source_dir::String, target_dir::AbstractString)
    mkpath(target_dir)

    file_mapping = Dict(
        "model.mps" => "MibSinstance.mps",
        "model.aux" => "MibSinstance.aux",
        "mibs.par" => "mibs.par",
        "mibs_output.txt" => "mibs_output.txt",
        "mibs_errors.txt" => "mibs_errors.txt",
    )

    for (source_name, target_name) in file_mapping
        source = joinpath(source_dir, source_name)
        if isfile(source)
            cp(source, joinpath(target_dir, target_name); force = true)
        end
    end
    return nothing
end

function process_mibs_log_text!(stats, logtext::String)
    match_nodes = match(r"Number of nodes processed:\s+(\d+)", logtext)
    match_runtime = match(r"Search wall-clock time:\s+([0-9.]+)", logtext)
    match_gap = match(r"Relative optimality gap is\s+([0-9.]+)%", logtext)

    nodes = isnothing(match_nodes) ? missing : parse(Int, match_nodes.captures[1])
    runtime = isnothing(match_runtime) ? missing : parse(Float64, match_runtime.captures[1])
    gap = isnothing(match_gap) ? missing : parse(Float64, match_gap.captures[1])

    _set_stat!(stats, "BNodes", nodes)
    _set_stat!(stats, "runtime", runtime)
    _set_stat!(stats, "gap", gap)
end
