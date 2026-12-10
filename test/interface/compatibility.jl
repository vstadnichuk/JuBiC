using JuBiC, JuMP, Test
import MathOptInterface as MOI

struct _UnknownTestSolver <: AbstractJuBiCSolver end

# Every compatibility rule as one row: the model (see `interface_model_variant`),
# the solver, the expected report status, the expected issue codes (as a set),
# and decisions the report must contain. Add a row when a rule is added.
const COMPATIBILITY_CASES = [
    # model                  solver                                    status                    issue codes                                     decisions
    ("simple",               GBC(),                                    COMPATIBLE,               [],                                             Dict(:partial_decomposition => true, :subsolver_Sub0 => :jump_model)),
    ("simple",               GBC(partial_decomposition=false),         COMPATIBLE,               [],                                             Dict(:partial_decomposition => false)),
    ("simple",               MibS(),                                   COMPATIBLE,               [],                                             Dict()),
    ("simple",               StrongDuality(),                          COMPATIBLE,               [],                                             Dict(:product => :indicator)),
    # BlC: big-M modes and built-in bilevel subsolvers
    ("simple",               BlC(),                                    INCOMPATIBLE,             [:missing_bilevel_subsolver],                   Dict(:blc_mode => :auto)),
    ("simple",               BlC(big_m=:user),                         INCOMPATIBLE,             [:missing_big_m, :missing_bilevel_subsolver],   Dict(:blc_mode => :auto)),
    ("simple",               BlC(follower=:mibs),                      COMPATIBLE,               [],                                             Dict(:blc_mode => :auto, :bilevel_subsolver_Sub0 => :mibs)),
    ("simple",               BlC(big_m=:auto, follower=:jump),         INCOMPATIBLE,             [:missing_big_m],                               Dict(:blc_mode => :auto)),
    ("big_m",                BlC(),                                    COMPATIBLE,               [],                                             Dict(:blc_mode => :user, :subsolver_Sub0 => :jump_model)),
    ("big_m",                BlC(big_m=:auto),                         INCOMPATIBLE,             [:missing_bilevel_subsolver],                   Dict(:blc_mode => :auto)),
    ("big_m",                BlC(big_m=:auto, follower=:jump),         COMPATIBLE,               [],                                             Dict(:blc_mode => :auto, :bilevel_subsolver_Sub0 => :jump)),
    ("partial_resources",    BlC(),                                    COMPATIBLE,               [],                                             Dict(:blc_mode => :user)),
    # custom subsolvers
    ("subsolver",            GBC(),                                    COMPATIBLE,               [],                                             Dict(:subsolver_Sub0 => :custom)),
    ("subsolver",            GBC(big_m_with_lc=true),                  INCOMPATIBLE,             [:missing_bilevel_subsolver],                   Dict()),
    ("subsolver",            BlC(big_m=:auto),                         INCOMPATIBLE,             [:missing_bilevel_subsolver],                   Dict()),
    ("subsolver_big_m",      BlC(big_m=:user),                         COMPATIBLE,               [],                                             Dict(:blc_mode => :user, :subsolver_Sub0 => :custom)),
    ("subsolver",            MibS(),                                   COMPATIBLE_WITH_WARNINGS, [:subsolver_ignored],                           Dict()),
    ("subsolver",            StrongDuality(),                          COMPATIBLE_WITH_WARNINGS, [:subsolver_ignored],                           Dict()),
    ("bilevel_subsolver",    BlC(),                                    COMPATIBLE,               [],                                             Dict(:blc_mode => :auto, :bilevel_subsolver_Sub0 => :custom)),
    ("bilevel_subsolver",    GBC(big_m_with_lc=true),                  COMPATIBLE,               [],                                             Dict(:bilevel_subsolver_Sub0 => :custom)),
    ("bilevel_subsolver",    BlC(follower=:mibs),                      COMPATIBLE_WITH_WARNINGS, [:bilevel_subsolver_ignored],                   Dict(:bilevel_subsolver_Sub0 => :mibs)),
    ("bilevel_subsolver",    MibS(),                                   COMPATIBLE_WITH_WARNINGS, [:subsolver_ignored],                           Dict()),
    ("one_of_two_bilevel",   BlC(big_m=:auto),                         INCOMPATIBLE,             [:missing_bilevel_subsolver],                   Dict(:bilevel_subsolver_SubTwo1 => :custom)),
    ("two_followers",        MibS(),                                   COMPATIBLE_WITH_WARNINGS, [:followers_merged],                            Dict()),
    # general linking constraints: transformed by GBC, BlC, and StrongDuality, passed as written to MibS
    ("general_linking",      GBC(),                                    COMPATIBLE,               [],                                             Dict(:transformed_linking => Dict("Sub0" => [1, 2]))),
    ("general_linking",      StrongDuality(),                          COMPATIBLE,               [],                                             Dict(:transformed_linking => Dict("Sub0" => [1, 2]))),
    ("general_linking",      BlC(big_m = :auto, follower = :mibs),     INCOMPATIBLE,             [:general_linking],                             Dict()),
    ("general_linking",      MibS(),                                 COMPATIBLE,               [],                                             Dict()),
    ("integer_linking",      GBC(),                                    INCOMPATIBLE,             [:nonbinary_linking],                           Dict()),
    ("integer_linking",      StrongDuality(),                          INCOMPATIBLE,             [:nonbinary_linking],                           Dict()),
    ("integer_linking",      MibS(),                                   COMPATIBLE,               [],                                             Dict()),
    ("general_linking_subsolver", GBC(),                              INCOMPATIBLE,             [:general_linking_custom_subsolver],            Dict()),
    # StrongDuality and unknown solvers
    ("simple",               StrongDuality(product=:big_m),            INCOMPATIBLE,             [:missing_big_m],                               Dict()),
    ("big_m",                StrongDuality(product=:big_m),            COMPATIBLE,               [],                                             Dict(:product => :big_m)),
    ("simple",               StrongDuality(product=:other),            INCOMPATIBLE,             [:invalid_parameter],                           Dict()),
    ("simple",               BlC(big_m=:sometimes),                    INCOMPATIBLE,             [:invalid_parameter, :missing_bilevel_subsolver], Dict()),
    ("simple",               BlC(follower=:magic),                     INCOMPATIBLE,             [:invalid_parameter],                           Dict()),
    ("simple",               _UnknownTestSolver(),                     INCOMPATIBLE,             [:unknown_solver],                              Dict()),
    # model structure (the same for every solver)
    ("coupled",              GBC(),                                    INCOMPATIBLE,             [:coupling_constraint],                         Dict()),
    ("coupled",              MibS(),                                   INCOMPATIBLE,             [:coupling_constraint],                         Dict()),
    ("plain_linking",        GBC(),                                    INCOMPATIBLE,             [:leader_variable_in_follower, :no_linking],    Dict()),
    ("follower_issues",      GBC(),                                    INCOMPATIBLE,             [:leader_variable_in_follower, :follower_coupling, :foreign_variable_in_follower_objective], Dict()),
    ("broken_structure",     GBC(),                                    INCOMPATIBLE,             [:no_linking, :nonbinary_linking, :unsupported_constraint, :no_follower_objective], Dict()),
    ("empty",                GBC(),                                    COMPATIBLE_WITH_WARNINGS, [:no_followers, :no_leader_objective],          Dict()),
]

function test_compatibility_rules()
    for (name, solver, status, codes, decisions) in COMPATIBILITY_CASES
        report = check_compatibility(interface_model_variant(name), solver)
        ok = report.status == status &&
             Set(issue.code for issue in report.issues) == Set(codes) &&
             all(get(report.decisions, k, nothing) == v for (k, v) in decisions)
        ok || @error "Unexpected compatibility report for model \"$(name)\"" report
        @test ok
    end
end

"""`optimize!` on an incompatible model returns INVALID_MODEL without solving or throwing."""
function test_incompatible_model_status()
    model = interface_model_variant("coupled")
    @test optimize!(model).status == MOI.INVALID_MODEL
    @test termination_status(model) == MOI.INVALID_MODEL
    @test compatibility_report(model).status == INCOMPATIBLE
    @test !has_values(model)
    @test_throws ArgumentError objective_value(model)
end

"""A model without followers is solved as its leader MIP by every solver."""
function test_single_level_model()
    for solver in (GBC(time_limit=60.0), BlC(time_limit=60.0), StrongDuality(time_limit=60.0))
        model = JuBiCModel()
        @variable(Upper(model), x[1:3], Bin)
        @constraint(Upper(model), x[1] + x[2] + x[3] <= 2)
        @objective(Upper(model), Max, 3x[1] + 2x[2] + 4x[3] + 1)
        r = optimize!(model, solver)
        @test r.status == MOI.OPTIMAL
        @test objective_value(model) ≈ 8.0
        @test value(model, x) ≈ [1.0, 0.0, 1.0]
    end
end

@testset "Rules" begin test_compatibility_rules() end
@testset "Models without followers" begin test_single_level_model() end
@testset "Incompatible models are not solved" begin test_incompatible_model_status() end
