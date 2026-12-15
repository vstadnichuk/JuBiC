# Numerical safeguards of the cut generation. Each test drives one cut
# generation step with a mock subsolver into a numerically bad situation and
# checks that the solver flags the run as "Numerics" instead of failing or
# adding a wrong cut.

using JuBiC, JuMP, Gurobi, Test
import JuBiC: ConSubsolCut, ConnectorLP, ConnectorLP_BlC, SubSolution, SubSolver,
    genBenders_cut!, genBenderslike_cut!

_numerics_tempdir() = JuBiC.repo_local_tempdir("tests", "numerics"; prefix="numerics_test")

############ Mock subsolvers ############

"""Subsolver whose GBC separation always returns the same follower solution."""
mutable struct MockDuplicateSubSolver <: SubSolver
    name::String
    mip_model::Model
    A::Vector{Int}
end

JuBiC.name(s::MockDuplicateSubSolver) = s.name
JuBiC.check(s::MockDuplicateSubSolver, params::SolverParam) = nothing
JuBiC.capacity_linking(s::MockDuplicateSubSolver, a, params::SolverParam) = 1
JuBiC.compute_lower_bound_master_contribution(s::MockDuplicateSubSolver, params::SolverParam, time_limit) = 0.0
JuBiC.solve_sub_for_x(s::MockDuplicateSubSolver, xvals, params::SolverParam, time_limit) =
    (true, 0.0, 1.0e9, Dict(a => 0.0 for a in s.A))
# the form without leader_weight (supported for leader_weight = 1)
JuBiC.separation!(s::MockDuplicateSubSolver, sval, gvals, kvals::Dict, params::SolverParam, time_limit) =
    SubSolution(true, 0.0, 1000.0, sval - 1.0, [1])
JuBiC.set_nthreads(s::MockDuplicateSubSolver, n) = nothing

"""Subsolver whose second bilevel separation call (the Pareto refinement) throws."""
mutable struct MockParetoFailureSubSolver <: SubSolver
    name::String
    mip_model::Model
    A::Vector{Int}
    calls::Int
end

JuBiC.name(s::MockParetoFailureSubSolver) = s.name
JuBiC.check(s::MockParetoFailureSubSolver, params::SolverParam) = nothing
JuBiC.capacity_linking(s::MockParetoFailureSubSolver, a, params::SolverParam) = 1
JuBiC.solve_sub_for_x(s::MockParetoFailureSubSolver, xvals, params::SolverParam, time_limit) =
    (true, 1.0, 0.0, Dict(a => 0.0 for a in s.A))
function JuBiC.separation_BlC!(s::MockParetoFailureSubSolver, sval, kvals::Dict, params::SolverParam, time_limit)
    s.calls += 1
    s.calls == 1 && return SubSolution(false, 0.0, 1.0, 1.0, Int[])
    error("forced Pareto refinement failure")
end
JuBiC.set_nthreads(s::MockParetoFailureSubSolver, n) = nothing

############ Tests ############

"""
GBC: the connector LP (s = 1e9, g = 1e6) regenerates a follower solution that is
already in the cut pool. The duplicate is not added again and the run is
flagged as "Numerics", but a valid optimality cut is still returned. The row of
the follower optimum from `solve_sub_for_x` is added to the pool before the
first connector solve.
"""
function test_gbc_duplicate_cut()
    A = [1]
    master = Model(optimizer)
    @variable(master, x[A], Bin)

    sub_model = Model(optimizer)
    set_silent(sub_model)
    connector_lp = Model(optimizer)
    set_silent(connector_lp)
    @variable(connector_lp, s <= 1.0e9)
    @variable(connector_lp, k[A] >= 0)
    @variable(connector_lp, 0 <= g <= 1.0e9)
    @constraint(connector_lp, s == 1.0e9)
    @constraint(connector_lp, g == 1.0e6)
    @constraint(connector_lp, k[1] == 0.0)

    connector = ConnectorLP(connector_lp, A, Dict(a => x[a] for a in A),
        MockDuplicateSubSolver("SubDuplicate", sub_model, A), 0.0, nothing,
        ConSubsolCut[ConSubsolCut([1], 1000.0, 0.0)], 0, Dict{Symbol,Any}())
    parameter = GBCparam(GurobiSolver(), false, _numerics_tempdir(), "lp", PARETO_NONE, 60.0)

    feas, cut, bigMcut, pobj = genBenders_cut!(connector, Dict(1 => 0.0), parameter, 60.0)

    @test !feas && bigMcut === nothing
    @test pobj ≈ 1.0e9 && cut.constant > 0.0
    # pool: the duplicated pricing row (once) and the row of the follower optimum
    @test length(connector.my_subsolutions) == 2
    @test parameter.stats.data["GBCStatus"] == "Numerics"
    @test parameter.stats.data["Opt_status_override"] == "Numerics"
end

"""
BlC with automatic big-M: the Pareto refinement of a cut fails. The solver falls
back to the cut it already has and flags the run as "Numerics".
"""
function test_blclag_pareto_fallback()
    A = [1]
    master = Model(optimizer)
    @variable(master, x[A], Bin)

    sub_model = Model(optimizer)
    set_silent(sub_model)
    connector_lp = Model(optimizer)
    set_silent(connector_lp)
    @variable(connector_lp, -10.0 <= s <= 10.0)
    @variable(connector_lp, k[A] >= 0)
    @constraint(connector_lp, k[1] == 0.0)

    connector = ConnectorLP_BlC(connector_lp, A, Dict(a => x[a] for a in A),
        MockParetoFailureSubSolver("SubParetoFailure", sub_model, A, 0),
        JuBiC.ConSubsolCut_BlC[], Dict{Symbol,Any}())
    parameter = BlCLagparam(GurobiSolver(), false, _numerics_tempdir(), "lp", PARETO_OPTIMALITY_ONLY, true, 60.0)

    cut, pobj, cutcoeff = genBenderslike_cut!(connector, Dict(1 => 0.0), parameter, 60.0)

    @test pobj ≈ 1.0 && cut.constant ≈ 1.0 && cutcoeff[1] == 0
    @test parameter.stats.data["BlCLagStatus"] == "Numerics"
    @test parameter.stats.data["Opt_status_override"] == "Numerics"
end

@testset "GBC: duplicate cut" begin test_gbc_duplicate_cut() end
@testset "BlC (automatic big-M): failed Pareto refinement" begin test_blclag_pareto_fallback() end
