# Status of a JuBiC solve, as a MathOptInterface termination status.
#
# Historically, every solver writes its own status string into `RunStats`
# ("Opt_status", "GBCStatus", "BlCStatus", "MibSStatus", ...). These strings
# are translated directly into `MOI.TerminationStatusCode`s, the statuses JuMP
# users already know.

import JuMP
import MathOptInterface as MOI

const _STATUS_LABELS = Dict{String,MOI.TerminationStatusCode}(
    "Optimal" => MOI.OPTIMAL,
    "Suboptimal" => MOI.LOCALLY_SOLVED,
    "Timelimit" => MOI.TIME_LIMIT,
    "Timeout" => MOI.TIME_LIMIT,
    "Timeout_Submodel" => MOI.TIME_LIMIT,
    "Timeout_Subsolver" => MOI.TIME_LIMIT,
    "Infeasible" => MOI.INFEASIBLE,
    "Infeasible_or_Unbounded" => MOI.INFEASIBLE_OR_UNBOUNDED,
    "Dual_Infeasible" => MOI.DUAL_INFEASIBLE,
    "Interrupted" => MOI.INTERRUPTED,
    "Memory_Limit" => MOI.MEMORY_LIMIT,
    "Numerical_Error" => MOI.NUMERICAL_ERROR,
    "Numerics" => MOI.NUMERICAL_ERROR,
    "Terminate" => MOI.OTHER_ERROR,
    "Terminate_MibS" => MOI.OTHER_ERROR,
    "Error" => MOI.OTHER_ERROR,
    "OptimizeNotCalled" => MOI.OTHER_ERROR,
    "NoOptimalSolution" => MOI.OTHER_ERROR,
    "Started" => MOI.OTHER_ERROR,  # MibS never reached a final status
)

"""
    status_from_label(label::AbstractString) -> MOI.TerminationStatusCode

Translate one of JuBiC's historical status labels into a MathOptInterface
termination status. Labels ending in `_Numerics` (for example `"Opt_Numerics"`)
map to `NUMERICAL_ERROR`. Unknown labels map to `OTHER_ERROR`.
"""
function status_from_label(label::AbstractString)
    haskey(_STATUS_LABELS, label) && return _STATUS_LABELS[label]
    endswith(label, "_Numerics") && return MOI.NUMERICAL_ERROR
    return MOI.OTHER_ERROR
end

"""
    termination_status(stats::RunStats) -> MOI.TerminationStatusCode

Derive the termination status from the statistics of a finished run. The
solver-specific keys (`GBCStatus`, `BlCStatus`, `BlCLagStatus`, `MibSStatus`)
take precedence when they report an abnormal termination, because some
solvers do not set `Opt_status` in that case. Without any status,
`OPTIMIZE_NOT_CALLED` is returned.
"""
function JuMP.termination_status(stats::RunStats)
    data = stats.data
    for key in ("GBCStatus", "BlCStatus", "BlCLagStatus")
        if haskey(data, key)
            status = status_from_label(String(data[key]))
            status in (MOI.TIME_LIMIT, MOI.NUMERICAL_ERROR, MOI.OTHER_ERROR) && return status
        end
    end
    haskey(data, "Opt_status") && return status_from_label(String(data["Opt_status"]))
    haskey(data, "MibSStatus") && return status_from_label(String(data["MibSStatus"]))
    return MOI.OPTIMIZE_NOT_CALLED
end

"""
    record_solver_error!(stats::RunStats, err)

Store the message of an exception that ended a solve under the key `"Error"`
(as `MibSSolver` does), so that callers such as the Interface can report it.
"""
record_solver_error!(stats::RunStats, err) = (stats.data["Error"] = sprint(showerror, err); nothing)

"""
    has_solution(status::MOI.TerminationStatusCode) -> Bool

Return whether a run with this status may carry a primal solution.
"""
has_solution(status::MOI.TerminationStatusCode) =
    status in (MOI.OPTIMAL, MOI.LOCALLY_SOLVED, MOI.TIME_LIMIT, MOI.NUMERICAL_ERROR, MOI.INTERRUPTED, MOI.MEMORY_LIMIT)
