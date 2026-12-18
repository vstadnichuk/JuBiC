# JuBiC test suite.
#
# Every test file belongs to a group (the JuBiC block it covers) and has a key:
#
#   julia --project=. test/runtests.jl                       # default groups
#   julia --project=. test/runtests.jl core interface        # whole groups
#   julia --project=. test/runtests.jl core/numerics addon/mibs
#   julia --threads 2 --project=. test/runtests.jl parallel  # needs 2 Julia threads
#   julia --project=. test/runtests.jl list                  # print all tests
#
# The selection can also be given as JUBIC_TESTS="core/gbc interface" or as
# `Pkg.test("JuBiC"; test_args=["core/gbc"])`. JUBIC_TEST_VERBOSE=1 prints the
# results per group and per file.
#
# Some tests need an optional resource (see REQUIREMENTS). If it is missing,
# the test file is not run; a warning names it before the tests start.

include("testutils.jl")
include(joinpath("fixtures", "simple_bilevel.jl"))

const TESTS = [
    (group="core", key="labeling", title="Labeling algorithm", requires=nothing),
    (group="core", key="status", title="Solve status", requires=nothing),
    (group="core", key="gbc", title="GBC solver", requires=nothing),
    (group="core", key="blclag", title="BlC with automatic big-M", requires=nothing),
    (group="core", key="numerics", title="Numerical safeguards", requires=nothing),
    (group="core", key="bvh", title="BVH cuts", requires=nothing),
    (group="core", key="gbc_timeout", title="GBC time limit", requires=nothing),
    (group="parallel", key="gbc", title="GBC with parallel separation", requires=:threads),
    (group="addon", key="mibs", title="MibS", requires=:mibs),
    (group="addon", key="strong_duality", title="StrongDuality", requires=nothing),
    (group="addon", key="bvh_timeout", title="BVH time limit", requires=nothing),
    (group="interface", key="modeling", title="Modeling", requires=nothing),
    (group="interface", key="compatibility", title="Compatibility", requires=nothing),
    (group="interface", key="coupling", title="Coupling constraints", requires=nothing),
    (group="interface", key="mapping", title="Parameter and result mapping", requires=nothing),
    (group="interface", key="custom_subsolver", title="Custom subsolvers", requires=nothing),
    (group="interface", key="bvh", title="BVH", requires=nothing),
    (group="interface", key="io", title="Input and output", requires=nothing),
    (group="interface", key="bileveljump", title="Conversion to BilevelJuMP", requires=nothing),
    (group="benchmark", key="experiments", title="Experiments", requires=nothing),
    (group="networks", key="generator", title="Network instance generator", requires=nothing),
    (group="networks", key="arc_model", title="Arc formulation", requires=nothing),
    (group="networks", key="path_model", title="Path formulation", requires=nothing),
]
const DEFAULT_GROUPS = ["core", "parallel", "addon", "interface", "benchmark"]

const REQUIREMENTS = Dict(
    :mibs => ("a working MibS binary", mibs_available),
    :threads => ("Julia started with at least 2 threads (julia --threads 2)", () -> Threads.nthreads() >= 2),
)

_test_id(t) = "$(t.group)/$(t.key)"
_test_file(t) = t.group == "networks" ? joinpath("..", "examples", "HNDP", "hndp_$(t.key)_tests.jl") : "$(t.group)/$(t.key).jl"

function _selected_tests()
    requested = isempty(ARGS) ? split(get(ENV, "JUBIC_TESTS", ""), r"[,\s]+"; keepempty=false) : String.(ARGS)
    if requested == ["list"]
        for t in TESTS
            println(rpad(_test_id(t), 28), t.title, isnothing(t.requires) ? "" : "  (needs $(REQUIREMENTS[t.requires][1]))")
        end
        exit(0)
    end
    isempty(requested) && return [t for t in TESTS if t.group in DEFAULT_GROUPS]
    selected = [t for t in TESTS if t.group in requested || _test_id(t) in requested]
    known = union(Set(t.group for t in TESTS), Set(_test_id(t) for t in TESTS))
    unknown = setdiff(requested, known)
    isempty(unknown) || error("Unknown test(s) $(join(unknown, ", ")). Run `julia --project=. test/runtests.jl list` to see all tests.")
    return selected
end

const SELECTED_TESTS = let selected = _selected_tests()
    # tests whose requirement is missing are not run (and not counted)
    skipped = filter(t -> !isnothing(t.requires) && !REQUIREMENTS[t.requires][2](), selected)
    for t in skipped
        reason = t.requires == :mibs && get(ENV, "JUBIC_TEST_MIBS", "auto") == "0" ?
            "disabled with JUBIC_TEST_MIBS=0" : "needs $(REQUIREMENTS[t.requires][1])"
        @warn "Not running $(_test_id(t)): $(reason)."
    end
    setdiff(selected, skipped)
end
@info "Running JuBiC tests: $(join(_test_id.(SELECTED_TESTS), ", "))"

logger, io = JuBiC.new_file_logger(logging_folder * "/debuglog.txt", true)
try
    with_logger(logger) do
        verbose = get(ENV, "JUBIC_TEST_VERBOSE", "0") == "1"
        @testset "JuBiC" verbose = verbose begin
            for group in unique(t.group for t in SELECTED_TESTS)
                @testset "$(group)" verbose = verbose begin
                    for t in filter(t -> t.group == group, SELECTED_TESTS)
                        @testset "$(t.title)" begin
                            include(joinpath(TEST_ROOT, _test_file(t)))
                        end
                    end
                end
            end
        end
    end
finally
    close(io)
end
