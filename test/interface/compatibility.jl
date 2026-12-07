using JuBiC, JuMP, Test
import MathOptInterface as MOI

_codes(report) = [issue.code for issue in report.issues]

struct _UnknownTestSolver <: AbstractJuBiCSolver end

@testset "Compatible model" begin
    model, x, y = build_interface_simple_bilevel()
    report = check_compatibility(model)                 # default solver: GBC
    @test report.solver == "GBC"
    @test report.status == COMPATIBLE
    @test isempty(report.issues)
    @test report.decisions[:partial_decomposition] == true
    @test check_compatibility(model, GBC(partial_decomposition=false)).decisions[:partial_decomposition] == false
    @test check_compatibility(model, MibS()).status == COMPATIBLE
end

@testset "Generic structural checks" begin
    empty = JuBiCModel()
    report = check_compatibility(empty, GBC())
    @test report.status == INCOMPATIBLE
    @test :no_followers in _codes(report)
    @test :no_leader_objective in _codes(report)

    model = JuBiCModel()
    @variable(Upper(model), x, Bin)
    @variable(Upper(model), w >= 0)
    F = Follower(model, "unlinked")
    @variable(F, y, Bin)
    G = Follower(model, "continuous")
    @variable(G, 0 <= z <= 1)
    add_linking!(G, [1], Dict(1 => z), Dict(1 => x))
    H = Follower(model, "quadratic")
    @variable(H, v[1:2], Bin)
    @constraint(H, v[1] * v[2] <= 1)
    add_linking!(H, [2], Dict(2 => v[1]), Dict(2 => x))
    @objective(Upper(model), Min, x)
    report = check_compatibility(model, GBC())
    @test report.status == INCOMPATIBLE
    @test :no_linking in _codes(report)
    @test :nonbinary_linking in _codes(report)
    @test :unsupported_constraint in _codes(report)
    @test :no_follower_objective in _codes(report)     # warning

    coupled, x2, y2 = build_interface_simple_bilevel()
    @constraint(Upper(coupled), x2[1] + y2[2] <= 1)
    for solver in (GBC(), BlC(), MibS())
        report = check_compatibility(coupled, solver)
        @test report.status == INCOMPATIBLE
        @test :coupling_constraint in _codes(report)
    end
end

@testset "BlC big-M modes" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")

    # no big-M and no bilevel subsolver: automatic big-M is not possible
    report = check_compatibility(model, BlC())                      # :auto_if_missing
    @test report.status == INCOMPATIBLE
    @test report.decisions[:blc_mode] == :auto
    @test :missing_bilevel_subsolver in _codes(report)

    report = check_compatibility(model, BlC(big_m=:user))           # warning + fallback, then missing bilevel subsolver
    @test report.status == INCOMPATIBLE
    @test :missing_big_m in _codes(report)
    @test :missing_bilevel_subsolver in _codes(report)
    @test report.decisions[:blc_mode] == :auto

    # an explicitly chosen built-in bilevel subsolver
    report = check_compatibility(model, BlC(follower=:mibs))
    @test report.status == COMPATIBLE
    @test report.decisions[:bilevel_subsolver_Sub0] == :mibs

    report = check_compatibility(model, BlC(big_m=:auto, follower=:jump))
    @test report.status == INCOMPATIBLE                             # bilevel JuMP subsolver needs big-M
    @test :missing_big_m in _codes(report)

    set_big_m(F, a -> 100.0)
    @test check_compatibility(model, BlC()).decisions[:blc_mode] == :user
    @test check_compatibility(model, BlC(big_m=:user)).status == COMPATIBLE
    report = check_compatibility(model, BlC(big_m=:auto))           # still needs a bilevel subsolver
    @test report.decisions[:blc_mode] == :auto
    @test :missing_bilevel_subsolver in _codes(report)
    report = check_compatibility(model, BlC(big_m=:auto, follower=:jump))
    @test report.status == COMPATIBLE
    @test report.decisions[:bilevel_subsolver_Sub0] == :jump

    @test check_compatibility(model, BlC(big_m=:sometimes)).status == INCOMPATIBLE
    @test check_compatibility(model, BlC(follower=:magic)).status == INCOMPATIBLE
end

@testset "BlC needs identical resource sets" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "u1")
    @variable(F, y[1:2], Bin)
    @linking(F, [a in 1:2], y[a] <= x[a])
    G = Follower(model, "u2")
    @variable(G, z[1:2], Bin)
    @linking(G, [a in 1:1], z[a] <= x[a])
    @objective(F, Min, -sum(y))
    @objective(G, Min, -sum(z))
    @objective(Upper(model), Min, x[1])
    set_big_m(model, (a, f) -> 10.0)
    # follower-specific resource subsets are padded when compiling BlC
    @test check_compatibility(model, BlC()).status == COMPATIBLE
    @test check_compatibility(model, GBC()).status == COMPATIBLE
end

@testset "Custom subsolvers" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_subsolver(F, enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    @test check_compatibility(model, GBC()).status == COMPATIBLE
    report = check_compatibility(model, GBC(big_m_with_lc=true))
    @test report.status == INCOMPATIBLE
    @test :missing_bilevel_subsolver in _codes(report)
    @test check_compatibility(model, BlC(big_m=:auto)).status == INCOMPATIBLE
    set_big_m(F, a -> 100.0)
    report = check_compatibility(model, BlC(big_m=:user))
    @test report.status == COMPATIBLE
    @test report.decisions[:subsolver_Sub0] == :custom
    report = check_compatibility(model, MibS())
    @test report.status == COMPATIBLE_WITH_WARNINGS
    @test :subsolver_ignored in _codes(report)
end

@testset "Bilevel subsolvers" begin
    model, x, y = build_interface_simple_bilevel()
    F = Follower(model, "Sub0")
    set_bilevel_subsolver(F, enumeration_bilevel_oracle([1, 2], simple_follower_response))
    report = check_compatibility(model, BlC())                      # automatic big-M with the custom bilevel subsolver
    @test report.status == COMPATIBLE
    @test report.decisions[:blc_mode] == :auto
    @test report.decisions[:bilevel_subsolver_Sub0] == :custom
    report = check_compatibility(model, GBC(big_m_with_lc=true))
    @test report.status == COMPATIBLE
    @test report.decisions[:bilevel_subsolver_Sub0] == :custom
    report = check_compatibility(model, BlC(follower=:mibs))        # built-in chosen explicitly
    @test report.status == COMPATIBLE_WITH_WARNINGS
    @test :bilevel_subsolver_ignored in _codes(report)
    report = check_compatibility(model, MibS())
    @test :subsolver_ignored in _codes(report)

    # every follower needs one
    two, _, _, _ = build_interface_two_follower()
    set_bilevel_subsolver(Follower(two, "SubTwo1"), q -> infeasible_response())
    report = check_compatibility(two, BlC(big_m=:auto))
    @test report.status == INCOMPATIBLE
    @test count(==(:missing_bilevel_subsolver), _codes(report)) == 1
    result = optimize!(two, BlC(big_m=:auto))
    @test result.status == MOI.INVALID_MODEL
end

@testset "StrongDuality and unknown solvers" begin
    model, x, y = build_interface_simple_bilevel()
    @test check_compatibility(model, StrongDuality()).status == COMPATIBLE
    # big-M linearization needs big-M values
    report = check_compatibility(model, StrongDuality(product=:big_m))
    @test report.status == INCOMPATIBLE
    @test :missing_big_m in _codes(report)
    set_big_m(Follower(model, "Sub0"), a -> 100.0)
    @test check_compatibility(model, StrongDuality(product=:big_m)).status == COMPATIBLE
    @test :invalid_parameter in _codes(check_compatibility(model, StrongDuality(product=:other)))
    # custom subsolvers are ignored with a warning
    set_subsolver(Follower(model, "Sub0"), enumeration_oracle(SIMPLE_FOLLOWER_SOLUTIONS))
    report = check_compatibility(model, StrongDuality())
    @test report.status == COMPATIBLE_WITH_WARNINGS
    @test :subsolver_ignored in _codes(report)
    @test :unknown_solver in _codes(check_compatibility(model, _UnknownTestSolver()))
end

@testset "Incompatible models return a status instead of throwing" begin
    model, x, y = build_interface_simple_bilevel()
    @constraint(Upper(model), x[1] + y[2] <= 1)
    result = optimize!(model)
    @test result.status == MOI.INVALID_MODEL
    @test termination_status(model) == MOI.INVALID_MODEL
    @test compatibility_report(model).status == INCOMPATIBLE
    @test !has_values(model)
    @test_throws ArgumentError objective_value(model)
    @test_throws ArgumentError value(model, x[1])
end
