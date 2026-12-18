# Way to pass parameters within solution process within the implemented solvers
# TODO: I do not think that having an own file for all parameters is a good idea, or?
# TODO: parameters implemented not clean

"""
Abstract supertype for solver-parameter objects passed to `solve_instance!`.

Concrete subtypes select the solver family and store runtime limits, logging
options, solver wrappers, and the `RunStats` object filled during the solve.
"""
abstract type SolverParam end

"""
    get_stats(param::SolverParam)

Return the 'RunStats' object where we should save the statistics.
"""
function get_stats(param::SolverParam)
    error("Please implement the function 'get_stats' for your own parameter settings.")
end

"""
    output_file_path(param::SolverParam)

Return the path to the output file (as String).
"""
function output_file_path(param::SolverParam)
    error(
        "Please implement the function 'output_file_path' for your own parameter settings.",
    )
end

"""
    should_debbug_print(param::SolverParam)

Return true if debbug text should be generated/printed.
"""
function should_debbug_print(param::SolverParam)
    error(
        "Please implement the function 'should_debbug_print' for your own parameter settings.",
    )
end

"""
    should_write_output_logs(param::SolverParam)

Return true if solver-side output artifacts such as log files, exported models,
and written solutions should be emitted.
"""
function should_write_output_logs(param::SolverParam)
    stats = get_stats(param)
    return Bool(get(stats.data, "enable_output_logs", true))
end

"""
    get_seed(param::SolverParam)

Return the random seed that should be forwarded to the underlying solver. If a
solver family does not support seeded execution, implementations may ignore the
value.
"""
function get_seed(param::SolverParam)
    return nothing
end

###### Parameters for GBCsolver, i.e., the generation of Bilevel Lagrangian Cuts ######

"""
Pareto-refinement mode used by GBC and BlCLag cut generation. Both Pareto
settings select, among the optimal connector solutions, the cut with the largest
value at a reference point (Magnanti–Wong, see `_pareto_direction`):
`PARETO_OPTIMALITY_ONLY` at a fixed heuristic point (small coefficients),
`PARETO_CORE_POINT` at the core point of Papadakos (LP connectors of GBC; the
combinatorial connector and BlCLag treat it as `PARETO_OPTIMALITY_ONLY`).
`PARETO_NONE` keeps the first optimal solution. `PARETO_OPTIMALITY_AND_FEASIBILITY`
is a legacy setting; it acts as `PARETO_OPTIMALITY_ONLY` with a warning.
"""
@enum ParetoCut begin
    PARETO_NONE  # No Pareto cuts used
    PARETO_OPTIMALITY_ONLY  # Pareto cuts used for optimality cuts
    PARETO_OPTIMALITY_AND_FEASIBILITY  # legacy: acts as PARETO_OPTIMALITY_ONLY
    PARETO_CORE_POINT  # Magnanti-Wong cuts at the core point of Papadakos (LP connectors of GBC)
end

function Base.string(po::ParetoCut)
    if po == PARETO_NONE
        return "None"
    elseif po == PARETO_OPTIMALITY_ONLY
        return "OPT"
    elseif po == PARETO_OPTIMALITY_AND_FEASIBILITY
        return "Both"
    elseif po == PARETO_CORE_POINT
        return "Core"
    else
        throw(ArgumentError("Unknown type of ParetoCut $(po)."))
    end
end

"""
Parameters for the Generalized Benders Cuts (`GBC`) solver.

Important options include the MIP solver wrapper, runtime and thread limits,
parallel separation, Pareto-cut mode, warm-start behavior for connector LPs,
and optional coefficient strengthening through BlC-style subroutines.
"""
struct GBCparam <: SolverParam
    solver::SolverWrapper
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files 
    file_format_output::Any  # the ending for the file format to write models to file, e.g."lp" or "mps". 
    stats::RunStats  # Store statistics of the run here

    runtime::Number  # the maximal runtime of the master MIP (in seconds)
    seed::Integer  # random seed passed to the underlying MIP solver
    threads_master::Integer # number of threads used in the master MIP problem
    threads_sub_con::Any  # number of threads assigned to each follower subsolver worker
    parallel_separation::Bool  # if true, solve follower separations concurrently

    pareto::ParetoCut  # setting for pareto optimality cuts
    warmstart::Bool  # if false, reset ConnectorLP after each iteration
    bigMwithLC::Bool  # if true, solve a second ConnectorLP to obtain big M coefficients 
    trim_coeff::Bool  # if true, use the bound on cut coefficients to also cutoff k-coeff. and big M generated from BlC-coefficients

    infinity_num::Any  # Number used in subroblems to add sufisticated lower and upper bounds. Set it to some positiv value that can be considered infinity in your problem
    connector_s_bound::Any  # Optional permanent upper bound on s of the dual connector; nothing: no bound
    g_round_digit::Int  # A numeric parameter for 'ConnectorLP'. See its documentation for details.
    integer_obj::Bool  # if true, the solver expects integer follower-risk objectives and integerized GBC cuts
    pareto_band_tolerance::Any  # absolute tolerance used to keep the original connector objective fixed during Pareto refinement
    blc_pareto_band_tolerance::Any  # absolute tolerance used to keep the original ConnectorLP_BlC objective fixed during Pareto refinement
    parallel_subsolvers::Integer  # number of follower workers allowed to run concurrently
    connector::Symbol  # :dual (connector LP solved as the dual), :primal (restricted Dantzig-Wolfe primal) or :combinatorial (closed form and greedy cover, no LP solver)
    combinatorial_cover::Symbol  # :combinatorial connector only: :incremental (keep the cover between rounds) or :rebuild
end

const CONNECTOR_KINDS = (:dual, :primal, :combinatorial)
const COMBINATORIAL_COVER_KINDS = (:incremental, :rebuild)

function _check_connector_kind(connector::Symbol)
    connector in CONNECTOR_KINDS ||
        throw(ArgumentError("Unknown connector $(connector). Supported: $(join(CONNECTOR_KINDS, ", "))."))
    return connector
end

function _check_combinatorial_cover(cover::Symbol)
    cover in COMBINATORIAL_COVER_KINDS ||
        throw(ArgumentError("Unknown combinatorial_cover $(cover). Supported: $(join(COMBINATORIAL_COVER_KINDS, ", "))."))
    return cover
end

# Full positional constructor without the cover of the combinatorial connector (incremental).
GBCparam(solver, debbug_out, output_folder_path, file_format_output, stats::RunStats, runtime, seed,
         threads_master, threads_sub_con, parallel_separation::Bool, pareto::ParetoCut, warmstart, bigMwithLC,
         trim_coeff, infinity_num, connector_s_bound, g_round_digit::Int, integer_obj::Bool,
         pareto_band_tolerance, blc_pareto_band_tolerance, parallel_subsolvers::Integer, connector::Symbol) =
    GBCparam(solver, debbug_out, output_folder_path, file_format_output, stats, runtime, seed,
        threads_master, threads_sub_con, parallel_separation, pareto, warmstart, bigMwithLC, trim_coeff,
        infinity_num, connector_s_bound, g_round_digit, integer_obj, pareto_band_tolerance,
        blc_pareto_band_tolerance, parallel_subsolvers, connector, :incremental)

# Full positional constructor without the connector kind (dual connector).
GBCparam(solver, debbug_out, output_folder_path, file_format_output, stats::RunStats, runtime, seed,
         threads_master, threads_sub_con, parallel_separation::Bool, pareto::ParetoCut, warmstart, bigMwithLC,
         trim_coeff, infinity_num, connector_s_bound, g_round_digit::Int, integer_obj::Bool,
         pareto_band_tolerance, blc_pareto_band_tolerance, parallel_subsolvers::Integer) =
    GBCparam(solver, debbug_out, output_folder_path, file_format_output, stats, runtime, seed,
        threads_master, threads_sub_con, parallel_separation, pareto, warmstart, bigMwithLC, trim_coeff,
        infinity_num, connector_s_bound, g_round_digit, integer_obj, pareto_band_tolerance,
        blc_pareto_band_tolerance, parallel_subsolvers, :dual)

function GBCparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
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
    integer_obj::Bool=false;
    connector_s_bound=nothing,
    parallel_subsolvers=1,
    connector::Symbol=:dual,
    combinatorial_cover::Symbol=:incremental,
)
    return GBCparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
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
        connector_s_bound,
        g_round_digit,
        integer_obj,
        1e-4,
        1e-4,
        parallel_subsolvers,
        _check_connector_kind(connector),
        _check_combinatorial_cover(combinatorial_cover),
    )
end

function GBCparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
    runtime,
    seed,
    threads_master,
    threads_sub_con,
    pareto,
    warmstart,
    bigMwithLC,
    trim_coeff,
    infinity_num,
    g_round_digit,
    integer_obj::Bool,
)
    return GBCparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
        runtime,
        seed,
        threads_master,
        threads_sub_con,
        false,
        pareto,
        warmstart,
        bigMwithLC,
        trim_coeff,
        infinity_num,
        nothing,
        g_round_digit,
        integer_obj,
        1e-4,
        1e-4,
        1,
    )
end

function GBCparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
    runtime,
    seed,
    threads_master,
    threads_sub_con,
    pareto,
    warmstart,
    bigMwithLC,
    trim_coeff,
    infinity_num,
    g_round_digit,
    integer_obj::Bool,
    pareto_band_tolerance,
    blc_pareto_band_tolerance;
    connector_s_bound=nothing,
    parallel_subsolvers=1,
    connector::Symbol=:dual,
    combinatorial_cover::Symbol=:incremental,
)
    return GBCparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
        runtime,
        seed,
        threads_master,
        threads_sub_con,
        false,
        pareto,
        warmstart,
        bigMwithLC,
        trim_coeff,
        infinity_num,
        connector_s_bound,
        g_round_digit,
        integer_obj,
        pareto_band_tolerance,
        blc_pareto_band_tolerance,
        parallel_subsolvers,
        _check_connector_kind(connector),
        _check_combinatorial_cover(combinatorial_cover),
    )
end

# Backward-compatible positional constructor used by existing clients that
# predate the connector_s_bound field.
function GBCparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
    runtime,
    seed,
    threads_master,
    threads_sub_con,
    parallel_separation::Bool,
    pareto::ParetoCut,
    warmstart,
    bigMwithLC,
    trim_coeff,
    infinity_num,
    g_round_digit,
    integer_obj::Bool,
    pareto_band_tolerance,
    blc_pareto_band_tolerance,
    parallel_subsolvers=1,
)
    return GBCparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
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
        nothing,
        g_round_digit,
        integer_obj,
        pareto_band_tolerance,
        blc_pareto_band_tolerance,
        parallel_subsolvers,
    )
end

GBCparam(solver, debbug_out, output_folder_path, file_format_output) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), 3600, 42, 8, 8, true, PARETO_OPTIMALITY_ONLY, true, false, true, 1e9, nothing, 0, false, 1e-4, 1e-4, 1)
GBCparam(solver, debbug_out, output_folder_path, file_format_output, pareto) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), 3600, 42, 8, 8, true, pareto, true, false, true, 1e9, nothing, 0, false, 1e-4, 1e-4, 1)
GBCparam(solver, debbug_out, output_folder_path, file_format_output, pareto, runtime) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, pareto, true, false, true, 1e9, nothing, 0, false, 1e-4, 1e-4, 1)
GBCparam(solver, debbug_out, output_folder_path, file_format_output, pareto, runtime, integer_obj::Bool) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, pareto, true, false, true, 1e9, nothing, 0, integer_obj, 1e-4, 1e-4, 1)
GBCparam(solver, debbug_out, output_folder_path, file_format_output, pareto, warmstart, bigMwithLC, trim_coeff, runtime) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, pareto, warmstart, bigMwithLC, trim_coeff, 1e9, nothing, 0, false, 1e-4, 1e-4, 1)
GBCparam(solver, debbug_out, output_folder_path, file_format_output, pareto, warmstart, bigMwithLC, trim_coeff, runtime, integer_obj::Bool) = GBCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, pareto, warmstart, bigMwithLC, trim_coeff, 1e9, nothing, 0, integer_obj, 1e-4, 1e-4, 1)

function get_stats(param::GBCparam)
    return param.stats
end

function output_file_path(param::GBCparam)
    return param.output_folder_path
end

function should_debbug_print(param::GBCparam)
    return param.debbug_out
end

function get_seed(param::GBCparam)
    return param.seed
end

###### Parameter for Benders-like Cuts Solver (BlCSolver) ######
"""
Parameters for the Benders-like Cuts (`BlC`) solver.

The parameters configure the MIP solver wrapper, output behavior, runtime and
thread limits, random seed, and whether follower separations are solved in
parallel.
"""
struct BLCparam <: SolverParam
    solver::SolverWrapper
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files 
    file_format_output::Any  # the ending for the file format to write models to file, e.g."lp" or "mps". 
    stats::RunStats  # Store statistics of the run here

    runtime::Any  # the maximal runtime of the master MIP (in seconds)
    seed::Integer  # random seed passed to the underlying MIP solver
    threads_master::Any  # number of threads used in the master MIP problem
    threads_sub_con::Any  # number of threads assigned to each follower subsolver worker
    parallel_separation::Bool  # if true, solve follower subproblems concurrently
    integer_obj::Bool  # if true, round follower-objective cut coefficients that are numerically close to integers
    parallel_subsolvers::Integer  # number of follower workers allowed to run concurrently
end

BLCparam(solver, debbug_out, output_folder_path, file_format_output, runtime; parallel_subsolvers=1) = BLCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, false, parallel_subsolvers)
BLCparam(solver, debbug_out, output_folder_path, file_format_output, runtime, integer_obj::Bool; parallel_subsolvers=1) = BLCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, true, integer_obj, parallel_subsolvers)
BLCparam(solver, debbug_out, output_folder_path, file_format_output; parallel_subsolvers=1) = BLCparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), 3600, 42, 8, 8, true, false, parallel_subsolvers)

# Preserve positional calls made before integer-objective and worker controls.
function BLCparam(solver, debbug_out, output_folder_path, file_format_output,
    stats::RunStats, runtime, seed, threads_master, threads_sub_con,
    parallel_separation::Bool, integer_obj::Bool=false; parallel_subsolvers=1)
    return BLCparam(solver, debbug_out, output_folder_path, file_format_output,
        stats, runtime, seed, threads_master, threads_sub_con,
        parallel_separation, integer_obj, parallel_subsolvers)
end


function get_stats(param::BLCparam)
    return param.stats
end

function output_file_path(param::BLCparam)
    return param.output_folder_path
end

function should_debbug_print(param::BLCparam)
    return param.debbug_out
end

function get_seed(param::BLCparam)
    return param.seed
end



###### Parameter for Benders-like Cuts Solver where we solve the Lagrangian dual (BlCSLagsolver) ######
"""
Parameters for the BlC solver variant with Lagrangian coefficient generation.

Besides the common solver, output, runtime, seed, and thread settings, this
type controls Pareto refinement, connector warm-start behavior, and numerical
big-M related bounds.
"""
struct BlCLagparam <: SolverParam
    solver::SolverWrapper
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files 
    file_format_output::Any  # the ending for the file format to write models to file, e.g."lp" or "mps". 
    stats::RunStats  # Store statistics of the run here

    runtime::Number  # the maximal runtime of the master MIP (in seconds)
    seed::Integer  # random seed passed to the underlying MIP solver
    threads_master::Integer # number of threads used in the master MIP problem
    threads_sub_con::Any  # number of threads assigned to each follower subsolver worker
    parallel_separation::Bool  # if true, solve follower separations concurrently

    pareto::ParetoCut  # setting for pareto optimality cuts
    warmstart::Bool  # if false, reset ConnectorLP after each iteration

    infinity_num::Any  # Number used in subroblems to add sufisticated lower and upper bounds. Set it to some positiv value that can be considered infinity in your problem
    blc_pareto_band_tolerance::Any  # absolute tolerance used to keep the original ConnectorLP_BlC objective fixed during Pareto refinement
    parallel_subsolvers::Integer  # number of follower workers allowed to run concurrently
end

function BlCLagparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
    runtime,
    seed,
    threads_master,
    threads_sub_con,
    parallel_separation,
    pareto,
    warmstart,
    infinity_num;
    parallel_subsolvers=1,
)
    return BlCLagparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
        runtime,
        seed,
        threads_master,
        threads_sub_con,
        parallel_separation,
        pareto,
        warmstart,
        infinity_num,
        1e-4,
        parallel_subsolvers,
    )
end

function BlCLagparam(
    solver,
    debbug_out,
    output_folder_path,
    file_format_output,
    stats::RunStats,
    runtime,
    seed,
    threads_master,
    threads_sub_con,
    pareto,
    warmstart,
    infinity_num;
    parallel_subsolvers=1,
)
    return BlCLagparam(
        solver,
        debbug_out,
        output_folder_path,
        file_format_output,
        stats,
        runtime,
        seed,
        threads_master,
        threads_sub_con,
        false,
        pareto,
        warmstart,
        infinity_num,
        1e-4,
        parallel_subsolvers,
    )
end

BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, runtime) = BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, false, PARETO_OPTIMALITY_ONLY, true, 1e9, 1e-4, 1)
BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, pareto, runtime) = BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, false, pareto, true, 1e9, 1e-4, 1)
BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, pareto, warmstart, runtime) = BlCLagparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, false, pareto, warmstart, 1e9, 1e-4, 1)

# Preserve the former full positional constructor, including Pareto tolerance.
function BlCLagparam(solver, debbug_out, output_folder_path, file_format_output,
    stats::RunStats, runtime, seed, threads_master, threads_sub_con,
    parallel_separation::Bool, pareto::ParetoCut, warmstart, infinity_num,
    blc_pareto_band_tolerance; parallel_subsolvers=1)
    return BlCLagparam(solver, debbug_out, output_folder_path, file_format_output,
        stats, runtime, seed, threads_master, threads_sub_con,
        parallel_separation, pareto, warmstart, infinity_num,
        blc_pareto_band_tolerance, parallel_subsolvers)
end


function get_stats(param::BlCLagparam)
    return param.stats
end

function output_file_path(param::BlCLagparam)
    return param.output_folder_path
end

function should_debbug_print(param::BlCLagparam)
    return param.debbug_out
end

function get_seed(param::BlCLagparam)
    return param.seed
end


###### Parameters for the BVH solver (Benders subproblem decomposition for LP followers) ######
"""
Parameters for the `BVH` solver.

The parameters configure the solver wrapper, output behavior, runtime and
thread limits, random seed, and the parallel separation of the followers.
`partial_decomposition` records whether the follower constraints were copied
into the master (the master itself is built by the caller).
"""
struct BVHparam <: SolverParam
    solver::SolverWrapper
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files
    file_format_output::Any  # the ending for the file format to write models to file, e.g."lp" or "mps".
    stats::RunStats  # Store statistics of the run here

    runtime::Any  # the maximal runtime (in seconds)
    seed::Integer  # random seed passed to the underlying solvers
    threads_master::Any  # number of threads used in the master MIP problem
    threads_sub_con::Any  # number of threads of each follower LP
    parallel_separation::Bool  # if true, separate the followers concurrently
    parallel_subsolvers::Integer  # number of follower workers allowed to run concurrently
    partial_decomposition::Bool  # whether the follower constraints are part of the master
    pareto::Symbol  # :none, :core_point (Magnanti-Wong at a core point) or :coefficients (small cut coefficients)
end

const BVH_PARETO_MODES = (:none, :core_point, :coefficients)

BVHparam(solver, debbug_out, output_folder_path, file_format_output, stats::RunStats, runtime, seed,
         threads_master, threads_sub_con, parallel_separation::Bool, parallel_subsolvers::Integer,
         partial_decomposition::Bool) =
    BVHparam(solver, debbug_out, output_folder_path, file_format_output, stats, runtime, seed,
        threads_master, threads_sub_con, parallel_separation, parallel_subsolvers, partial_decomposition, :none)

BVHparam(solver, debbug_out, output_folder_path, file_format_output, runtime) =
    BVHparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8, 8, false, 1, true)

get_stats(param::BVHparam) = param.stats
output_file_path(param::BVHparam) = param.output_folder_path
should_debbug_print(param::BVHparam) = param.debbug_out
get_seed(param::BVHparam) = param.seed


###### Parameter for the compact Solver (MIPSolver) that is a wrapper for underlying MIP solver ######
"""
Parameters for JuBiC's compact MIP wrapper.

Use this when the instance master is already a single JuMP MIP model and JuBiC
should only forward it to the configured MIP solver wrapper.
"""
struct MIPparam <: SolverParam
    solver::SolverWrapper
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files 
    file_format_output::Any  # the ending for the file format to write models to file, e.g."lp" or "mps". 
    stats::RunStats  # Store statistics of the run here

    runtime::Any  # the maximal runtime of the master MIP (in seconds)
    seed::Integer  # random seed passed to the underlying MIP solver
    threads_master::Any  # number of threads used in the master MIP problem
end

MIPparam(solver, debbug_out, output_folder_path, file_format_output, runtime) = MIPparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), runtime, 42, 8)
MIPparam(solver, debbug_out, output_folder_path, file_format_output) = MIPparam(solver, debbug_out, output_folder_path, file_format_output, RunStats(), 3600, 42, 8)


function get_stats(param::MIPparam)
    return param.stats
end

function output_file_path(param::MIPparam)
    return param.output_folder_path
end

function should_debbug_print(param::MIPparam)
    return param.debbug_out
end

function get_seed(param::MIPparam)
    return param.seed
end


###### Parameter for MibSSolver that is a wrapper for the MibS solver ######
"""
Parameters for JuBiC's direct MiBS wrapper.

This route expects an instance with a `MibSMaster` and delegates the solve to
MiBS rather than to JuBiC's native decomposition solvers.
"""
struct MibSparam <: SolverParam
    debbug_out::Bool  # if true, print additional output to files (debug messages and files during run of model)
    output_folder_path::Any  # path to where to store output files 
    stats::RunStats  # Store statistics of the run here
    runtime::Any  # requested runtime limit for MiBS in seconds
end

MibSparam(debbug_out, output_folder_path) = MibSparam(debbug_out, output_folder_path, RunStats(), 3600.0)
MibSparam(debbug_out, output_folder_path, stats::RunStats) = MibSparam(debbug_out, output_folder_path, stats, 3600.0)
MibSparam(debbug_out, output_folder_path, runtime::Real) = MibSparam(debbug_out, output_folder_path, RunStats(), Float64(runtime))
MibSparam(debbug_out, output_folder_path, runtime::Real, stats::RunStats) = MibSparam(debbug_out, output_folder_path, stats, Float64(runtime))


function get_stats(param::MibSparam)
    return param.stats
end

function output_file_path(param::MibSparam)
    return param.output_folder_path
end

function should_debbug_print(param::MibSparam)
    return param.debbug_out
end
