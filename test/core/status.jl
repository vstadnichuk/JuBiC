using JuBiC, JuMP, Test
import MathOptInterface as MOI

# Every status label a solver writes into RunStats, with the MOI status it maps
# to and whether a run with this status may carry a solution. Add a row here
# when a solver gets a new label.
const STATUS_CASES = [
    # label                       MOI status                    has solution
    ("Optimal",                   MOI.OPTIMAL,                  true),
    ("Suboptimal",                MOI.LOCALLY_SOLVED,           true),
    ("Timelimit",                 MOI.TIME_LIMIT,               true),
    ("Timeout",                   MOI.TIME_LIMIT,               true),
    ("Timeout_Submodel",          MOI.TIME_LIMIT,               true),
    ("Timeout_Subsolver",         MOI.TIME_LIMIT,               true),
    ("Infeasible",                MOI.INFEASIBLE,               false),
    ("Infeasible_or_Unbounded",   MOI.INFEASIBLE_OR_UNBOUNDED,  false),
    ("Dual_Infeasible",           MOI.DUAL_INFEASIBLE,          false),
    ("Interrupted",               MOI.INTERRUPTED,              true),
    ("Memory_Limit",              MOI.MEMORY_LIMIT,             true),
    ("Numerical_Error",           MOI.NUMERICAL_ERROR,          true),
    ("Numerics",                  MOI.NUMERICAL_ERROR,          true),
    ("Opt_Numerics",              MOI.NUMERICAL_ERROR,          true),   # any "*_Numerics"
    ("Terminate",                 MOI.OTHER_ERROR,              false),
    ("Terminate_MibS",            MOI.OTHER_ERROR,              false),
    ("Error",                     MOI.OTHER_ERROR,              false),
    ("OptimizeNotCalled",         MOI.OTHER_ERROR,              false),
    ("NoOptimalSolution",         MOI.OTHER_ERROR,              false),
    ("Started",                   MOI.OTHER_ERROR,              false),
    ("an unknown label",          MOI.OTHER_ERROR,              false),
]

# Which RunStats key decides the status: solver-specific failure statuses
# override "Opt_status"; "MibSStatus" is used when "Opt_status" is missing.
const RUNSTATS_CASES = [
    (Dict{String,Any}(),                                                     MOI.OPTIMIZE_NOT_CALLED),
    (Dict{String,Any}("Opt_status" => "Optimal"),                            MOI.OPTIMAL),
    (Dict{String,Any}("Opt_status" => "Optimal", "GBCStatus" => "Timeout_Submodel"), MOI.TIME_LIMIT),
    (Dict{String,Any}("Opt_status" => "Optimal", "BlCLagStatus" => "Numerics"), MOI.NUMERICAL_ERROR),
    (Dict{String,Any}("Opt_status" => "Optimal", "GBCStatus" => "Optimal"),  MOI.OPTIMAL),
    (Dict{String,Any}("BlCStatus" => "Terminate"),                           MOI.OTHER_ERROR),
    (Dict{String,Any}("MibSStatus" => "Optimal"),                            MOI.OPTIMAL),
    (Dict{String,Any}("MibSStatus" => "Timeout"),                            MOI.TIME_LIMIT),
]

function test_status_mapping()
    @test issubset(keys(JuBiC._STATUS_LABELS), first.(STATUS_CASES))   # the table lists every known label
    for (label, status, solution) in STATUS_CASES
        @test JuBiC.status_from_label(label) == status
        @test JuBiC.has_solution(status) == solution
    end
    for (data, status) in RUNSTATS_CASES
        stats = JuBiC.RunStats()
        merge!(stats.data, data)
        @test termination_status(stats) == status
    end
end

test_status_mapping()
