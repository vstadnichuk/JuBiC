import MathOptInterface as MOI
# Shared helpers for all JuBiC test groups.

using JuBiC, JuMP, Gurobi, Test, Logging, Dates

# Build each test model with a silent Gurobi environment so the suite reports
# test results instead of solver console output.
const TEST_ROOT = @__DIR__
optimizer = () -> JuBiC.get_next_optimizer(JuBiC.GurobiSolver())

const GBC_TEST_OBJ_ATOL = 2e-4

if !@isdefined(logging_folder)
    logging_folder = JuBiC.init_logging_folder()
end

"""
    failed_checks(name => ok, ...) -> Vector{String}

The names of the failed checks. Use it as one test for a group of checks,
`@test failed_checks(...) == String[]`; a failure then shows which checks failed.
"""
failed_checks(checks::Pair{String,Bool}...) = [name for (name, ok) in checks if !ok]

"""Whether `f()` throws an exception of type `T`."""
function throws(T::Type, f)
    try
        f()
    catch e
        return e isa T
    end
    return false
end

"""
    mibs_available() -> Bool

Whether MibS can be used in this environment. Controlled by the environment
variable `JUBIC_TEST_MIBS`: `"1"` (assume available), `"0"` (skip MibS tests),
or `"auto"` (default; probe once by solving a tiny bilevel model with a short
wall-clock limit).
"""
function mibs_available()
    global _MIBS_AVAILABLE
    if !@isdefined(_MIBS_AVAILABLE)
        setting = get(ENV, "JUBIC_TEST_MIBS", "auto")
        if setting == "1"
            _MIBS_AVAILABLE = true
        elseif setting == "0"
            _MIBS_AVAILABLE = false
        else
            _MIBS_AVAILABLE = _probe_mibs()
        end
    end
    return _MIBS_AVAILABLE
end

function _probe_mibs()
    model = JuBiCModel()
    @variable(Upper(model), x[1:1], Bin)
    F = Lower(model)
    @variable(F, y[1:1], Bin)
    @objective(F, Min, -y[1])
    @linking(F, [a in 1:1], y[a] <= x[a])
    @objective(Upper(model), Min, -x[1] + 2 * y[1])
    probe = with_logger(NullLogger()) do
        optimize!(model, MibS(time_limit=20.0))
    end
    return probe.status == MOI.OPTIMAL
end
