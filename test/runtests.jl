# JuBiC test suite.
#
# Tests are organized by the JuBiC block they cover:
#
#   core         decomposition solvers (GBC, BlC), subsolvers, status types
#   addon        external solvers integrated into JuBiC (MibS)
#   interface    bilevel modeling, compatibility checks, compilation, results
#   benchmark    batch/experiment runner
#   integration  cross-block regression tests
#   networks     HNDP model generation (examples/HNDP; slow, not run by default)
#
# Select groups with the environment variable JUBIC_TEST_GROUPS or with
# command-line arguments, e.g.
#
#   julia --project=. test/runtests.jl interface core
#   JUBIC_TEST_GROUPS=interface julia --project=. test/runtests.jl
#
# MibS-dependent tests are skipped when MibS does not work in the current
# environment (see `mibs_available` in testutils.jl).

include("testutils.jl")
include(joinpath("fixtures", "simple_bilevel.jl"))

const ALL_GROUPS = ["core", "addon", "interface", "benchmark", "integration", "networks"]
const DEFAULT_GROUPS = ["core", "addon", "interface", "benchmark", "integration"]

function _selected_groups()
    requested = isempty(ARGS) ? split(get(ENV, "JUBIC_TEST_GROUPS", ""), r"[,\s]+"; keepempty=false) : ARGS
    groups = isempty(requested) ? DEFAULT_GROUPS : String.(requested)
    unknown = setdiff(groups, ALL_GROUPS)
    isempty(unknown) || error("Unknown test group(s) $(join(unknown, ", ")). Known groups: $(join(ALL_GROUPS, ", ")).")
    return groups
end

const GROUP_FILES = Dict(
    "core" => [
        "Labeling" => "core/labeling.jl",
        "Solve status" => "core/status.jl",
        "GBC solver" => "core/gbc.jl",
        "BlCLag solver" => "core/blclag.jl",
        "Bilevel subsolvers" => "core/bilevel_subsolver.jl",
        "Custom (oracle) subsolver" => "core/oracle_subsolver.jl",
    ],
    "addon" => [
        "MibS solver" => "addon/mibs.jl",
    ],
    "interface" => [
        "Modeling" => "interface/modeling.jl",
        "Compatibility" => "interface/compatibility.jl",
        "Solving" => "interface/solve.jl",
        "Custom subsolver" => "interface/custom_subsolver.jl",
        "Solver configuration" => "interface/config.jl",
        "Input and output" => "interface/io.jl",
        "Batch experiments" => "interface/experiments.jl",
    ],
    "benchmark" => [
        "Batch solver" => "benchmark/batch.jl",
    ],
    "integration" => [
        "v0.6 integration" => "integration/integration_v06.jl",
    ],
    "networks" => [
        "HNDP model generation" => "../examples/HNDP/hndp_model_generation_tests.jl",
    ],
)

const SELECTED_GROUPS = _selected_groups()
@info "Running JuBiC test groups: $(join(SELECTED_GROUPS, ", "))"

logger, io = JuBiC.new_file_logger(logging_folder * "/debuglog.txt", true)
try
    with_logger(logger) do
        # One umbrella testset: a failing group no longer aborts the remaining groups.
        # JUBIC_TEST_VERBOSE=1 prints the results per group and per file.
        verbose = get(ENV, "JUBIC_TEST_VERBOSE", "0") == "1"
        @testset "JuBiC" verbose = verbose begin
            for group in SELECTED_GROUPS
                @testset "$(group)" verbose = verbose begin
                    for (name, file) in GROUP_FILES[group]
                        @testset "$(name)" begin
                            include(joinpath(TEST_ROOT, file))
                        end
                    end
                end
            end
        end
    end
finally
    close(io)
end
