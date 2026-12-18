using JuBiC, JuMP, Gurobi, Test
import MathOptInterface as MOI

_gbc_test_tempdir() = JuBiC.repo_local_tempdir("tests", "gbc"; prefix="gbc_test")

"""GBC parameters with the given connector."""
_gbc_param(folder; connector=:dual, pareto=PARETO_OPTIMALITY_ONLY) =
    GBCparam(GurobiSolver(), false, folder, "lp", JuBiC.RunStats(), 3600, 42, 8, 8, false, pareto, true,
        false, true, 1e9, 0, false; connector=connector)

"""The simple bilevel example (see `generate_gbc_simple_bilevel_instance`): optimum 1."""
function test_gbc_simple_bilevel()
    model = generate_gbc_simple_bilevel_instance()
    folder = logging_folder * "/gbc_simple_bilevel"
    mkpath(folder)
    parameter = GBCparam(GurobiSolver(), true, folder, "lp", PARETO_OPTIMALITY_ONLY)
    parameter.stats.data["enable_output_logs"] = true

    stats = solve_instance!(model, parameter)
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
end

"""
The connector time statistics: `ConnectorParetoStep` names how the Pareto step runs, only the
connector's own Pareto key is used, and `ConnectorLPTimeTotal` is the sum of the parts.
"""
function test_gbc_connector_time_stats()
    cases = [(:dual, PARETO_OPTIMALITY_ONLY, "hierarchical", ()),
             (:dual, PARETO_CORE_POINT, "separate phase", ("ConnectorLPTimeParetoDual",)),
             (:primal, PARETO_OPTIMALITY_ONLY, "separate phase", ("ConnectorLPTimeParetoPrimal",)),
             (:combinatorial, PARETO_OPTIMALITY_ONLY, "minimal cover", ()),
             (:dual, PARETO_NONE, "none", ())]
    failures = String[]
    for (connector, pareto, step, used) in cases
        stats = solve_instance!(generate_gbc_simple_bilevel_instance(), _gbc_param(_gbc_test_tempdir(); connector, pareto))
        d = stats.data
        ok = isapprox(d["Opt"], 1; atol=GBC_TEST_OBJ_ATOL) && d["ConnectorParetoStep"] == step &&
             all(d[k] == 0.0 for k in JuBiC.CONNECTOR_PARETO_TIME_KEYS if !(k in used)) &&
             isapprox(d["ConnectorLPTimeTotal"], sum(d[k] for k in JuBiC.CONNECTOR_TIME_KEYS if k != "ConnectorLPTimeTotal"); atol=1e-9)
        ok || push!(failures, "$(connector), $(pareto)")
    end
    @test failures == String[]
end

"""Write the simple instance to files, read it back, and solve the copy."""
function test_gbc_solver_instance_io_roundtrip()
    export_dir = _gbc_test_tempdir()
    output_GBC_solver_instance(generate_gbc_simple_bilevel_instance(), export_dir)
    @test isfile(joinpath(export_dir, "master.lp"))
    @test isfile(joinpath(export_dir, "sub_Sub0.lp"))
    @test isfile(joinpath(export_dir, "metadata.json"))

    imported = read_GBC_solver_instance(export_dir, GurobiSolver())
    @test imported.master isa Master
    @test only(imported.subproblems) isa SubSolverJuMP
    parameter = GBCparam(GurobiSolver(), true, _gbc_test_tempdir(), "lp", PARETO_OPTIMALITY_ONLY)
    stats = solve_instance!(imported, parameter)
    @test isapprox(stats.data["Opt"], 1; atol=GBC_TEST_OBJ_ATOL)
end

"""
Feasibility cuts. The leader minimizes x1 + x2, but the follower

    min 100  s.t.  y1 + y2 = 2,  y1 <= x1,  y2 <= x2

is infeasible unless both resources are open. Without feasibility cuts the
master stays at x = (0, 0); the optimum x = (1, 1) with objective 2 is only
reached through them.
"""
function test_gbc_feasibility_cuts()
    A = [1, 2]
    mm = Model(optimizer)
    @variable(mm, x[A], Bin)
    @objective(mm, Min, x[1] + x[2])
    master = Master(mm, A, Dict(a => x[a] for a in A), ["SubFeas0"])

    sub = Model(optimizer)
    set_silent(sub)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, y[1] + y[2] == 2)
    sub_obj = @expression(sub, AffExpr(100))
    @objective(sub, Min, sub_obj)
    subS = SubSolverJuMP("SubFeas0", sub, A, y, AffExpr(0), sub_obj, timelimit -> (false, 0))

    parameter = GBCparam(GurobiSolver(), false, _gbc_test_tempdir(), "lp", PARETO_OPTIMALITY_ONLY)
    stats = solve_instance!(Instance(master, [subS]), parameter)
    @test termination_status(stats) == MOI.OPTIMAL
    @test isapprox(stats.data["Opt"], 2; atol=GBC_TEST_OBJ_ATOL)
    @test stats.data["NFeasCuts"] >= 1
    @test round.(value.(x).data) == [1.0, 1.0]
end

"""
Cuts of a connector on a small non-zero-sum instance. The follower picks
at least one item of a knapsack (`min -v'y`, `w'y <= 4`, `Σ y >= 1`, `y <= x`); the leader pays
`r'y`. For every leader decision x̄ in turn (the cut pool is kept), the connector value equals the
optimistic leader value θ(x̄), the optimality cut is tight at x̄ and below θ everywhere, and a
feasibility cut separates x̄ from all leader decisions with a feasible follower. With
`PARETO_CORE_POINT`, the core point moves toward every x̄ in turn.
"""
function test_connector_cuts(connector, pareto=PARETO_OPTIMALITY_ONLY)
    A = [1, 2, 3, 4]
    v, w, r = [5, 4, 3, 2], [3, 2, 2, 1], [1, 6, 2, 7]
    X = [[(i >> (a - 1)) & 1 for a in A] for i in 0:15]
    Y = [[(i >> (a - 1)) & 1 for a in A] for i in 1:15]
    function theta(x)
        feasible = [y for y in Y if all(y .<= x) && sum(w .* y) <= 4]
        isempty(feasible) && return nothing
        best = minimum(-sum(v .* y) for y in feasible)
        return minimum(sum(r .* y) for y in feasible if -sum(v .* y) == best)
    end

    master = Model(optimizer)
    @variable(master, x[A], Bin)
    @variable(master, theta_var)
    sub = Model(optimizer)
    set_silent(sub)
    @variable(sub, y[A], Bin)
    @constraint(sub, sum(w[a] * y[a] for a in A) <= 4)
    @constraint(sub, sum(y) >= 1)
    follower_obj = @expression(sub, -sum(v[a] * y[a] for a in A))
    @objective(sub, Min, follower_obj)
    sub_solver = SubSolverJuMP("SubCuts", sub, A, y, @expression(sub, sum(r[a] * y[a] for a in A)),
        follower_obj, timelimit -> (false, 0))
    parameter = _gbc_param(_gbc_test_tempdir(); connector, pareto)
    JuBiC.ensure_worker_envs!(parameter.solver, 1)
    con = JuBiC.build_connectorLP(sub_solver, Dict(a => x[a] for a in A), theta_var, parameter, 60.0)

    cut_value(cut, xv) = value(z -> xv[findfirst(a -> x[a] == z, A)], cut)
    failures = String[]
    for xbar in X
        feas, cut, _, pobj = JuBiC.genBenders_cut!(con, Dict(a => Float64(xbar[a]) for a in A), parameter, 60.0)
        truth = theta(xbar)
        if feas != isnothing(truth)
            push!(failures, "x=$(xbar): feasibility flag $(feas)")
        elseif feas
            cut_value(cut, xbar) < 1 - 1e-6 || push!(failures, "x=$(xbar): feasibility cut does not cut off x")
            for xv in X
                !isnothing(theta(xv)) && cut_value(cut, xv) < 1 - 1e-6 &&
                    push!(failures, "x=$(xbar): feasibility cut cuts off the feasible $(xv)")
            end
        else
            isapprox(pobj, truth; atol=1e-3) || push!(failures, "x=$(xbar): connector value $(pobj) != $(truth)")
            isapprox(cut_value(cut, xbar), truth; atol=1e-3) || push!(failures, "x=$(xbar): cut not tight")
            for xv in X
                t = theta(xv)
                !isnothing(t) && cut_value(cut, xv) > t + 1e-3 &&
                    push!(failures, "x=$(xbar): cut $(cut_value(cut, xv)) above θ=$(t) at $(xv)")
            end
        end
        pareto == PARETO_CORE_POINT && JuBiC._update_core_point!(con, Dict(a => Float64(xbar[a]) for a in A))
    end
    @test failures == String[]
end

"""
At the time limit, the master incumbent x = (0, 0) was not separated. GBC reports the best
separated solution (x = (1, 0) with true value 6) instead.
"""
function test_gbc_time_limit_incumbent()
    A = [1, 2]
    mm = Model(optimizer)
    set_silent(mm)
    @variable(mm, x[A], Bin)
    @variable(mm, subObj[["S"]] >= 0)
    @objective(mm, Min, 1 + x[1] + x[2] + subObj["S"])
    optimize!(mm)  # x = (0, 0), subObj = 0, objective 1
    master = Master(mm, A, Dict(a => x[a] for a in A), ["S"])
    stored = Dict{VariableRef,Float64}(x[1] => 1.0, x[2] => 0.0, subObj["S"] => 4.0)
    verified = Dict{Symbol,Any}(:value => 6.0, :values => stored)

    @test JuBiC._report_gbc_incumbent!(master, subObj, ["S"], Dict(), verified, _gbc_param(_gbc_test_tempdir())) == 6.0
    @test JuBiC._gbc_xsol(master) == Dict(1 => 1.0, 2 => 0.0)
end

@testset "Simple bilevel example" begin test_gbc_simple_bilevel() end
@testset "Instance files round trip" begin test_gbc_solver_instance_io_roundtrip() end
@testset "Connector time statistics" begin test_gbc_connector_time_stats() end
@testset "Feasibility cuts" begin test_gbc_feasibility_cuts() end
@testset "Time limit: unseparated incumbent" begin test_gbc_time_limit_incumbent() end
@testset "Connector cuts: $(connector)" for connector in (:dual, :primal, :combinatorial)
    test_connector_cuts(connector)
end
@testset "Connector cuts: core point, $(connector)" for connector in (:dual, :primal)
    test_connector_cuts(connector, PARETO_CORE_POINT)
end
@testset "Two followers" begin test_gbc_two_follower() end
