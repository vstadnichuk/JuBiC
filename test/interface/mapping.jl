using JuBiC, JuMP, Test
import MathOptInterface as MOI

# How solver settings reach the Core/AddOn parameters. Each row is a solver
# configuration (as read by `solver_from_config`), the parameter type it must
# produce, and the parameter fields it must set. Add a row when a solver
# setting is added.
const PARAMETER_CASES = [
    (Dict("solver" => "GBC", "time_limit" => 60.0, "seed" => 7, "threads_master" => 2, "threads_sub" => 3,
          "parallel_separation" => true, "parallel_subsolvers" => 2, "pareto" => "Both", "warmstart" => false,
          "big_m_with_lc" => true, "trim_coeff" => false, "integer_objective" => true, "infinity" => 1e7,
          "connector_s_bound" => 5.0, "g_round_digit" => 2, "pareto_band_tolerance" => 1e-3,
          "blc_pareto_band_tolerance" => 1e-5, "output" => Dict("format" => "mps", "debug" => true)),
     GBCparam,
     (runtime=60.0, seed=7, threads_master=2, threads_sub_con=3, parallel_separation=true, parallel_subsolvers=2,
      pareto=PARETO_OPTIMALITY_AND_FEASIBILITY, warmstart=false, bigMwithLC=true, trim_coeff=false, integer_obj=true,
      infinity_num=1e7, connector_s_bound=5.0, g_round_digit=2, pareto_band_tolerance=1e-3,
      blc_pareto_band_tolerance=1e-5, file_format_output="mps", debbug_out=true)),
    (Dict("solver" => "BlC", "big_m" => "user", "time_limit" => 30.0, "seed" => 3, "threads_master" => 2,
          "threads_sub" => 1, "parallel_separation" => true, "parallel_subsolvers" => 2, "integer_objective" => true),
     BLCparam,
     (runtime=30.0, seed=3, threads_master=2, threads_sub_con=1, parallel_separation=true, parallel_subsolvers=2,
      integer_obj=true)),
    (Dict("solver" => "BlC", "big_m" => "auto", "follower" => "jump", "time_limit" => 20.0, "pareto" => "None",
          "warmstart" => false, "infinity" => 1e6, "blc_pareto_band_tolerance" => 1e-6),
     BlCLagparam,
     (runtime=20.0, pareto=PARETO_NONE, warmstart=false, infinity_num=1e6, blc_pareto_band_tolerance=1e-6)),
    (Dict("solver" => "MibS", "time_limit" => 15.0, "output" => Dict("debug" => true)),
     MibSparam,
     (runtime=15.0, debbug_out=true)),
    (Dict("solver" => "StrongDuality", "time_limit" => 10.0, "seed" => 5, "threads" => 2),
     MIPparam,
     (runtime=10.0, seed=5, threads_master=2)),
]

# How a model is compiled for each solver: the model (see
# `interface_model_variant`), the solver, the master type, and the type of the
# follower subsolver.
const INSTANCE_CASES = [
    ("simple",            GBC(),                              Master,       SubSolverJuMP),
    ("subsolver",         GBC(),                              Master,       SubSolverOracle),
    ("bilevel_subsolver", GBC(big_m_with_lc=true),            Master,       SubSolverOracle),
    ("big_m",             BlC(big_m=:user),                   BlCMaster,    SubSolverJuMP),
    ("subsolver_big_m",   BlC(big_m=:user),                   BlCMaster,    SubSolverOracle),
    ("big_m",             BlC(big_m=:auto, follower=:jump),   BlCLagMaster, SubSolverBlCJuMP),
    ("bilevel_subsolver", BlC(big_m=:auto),                   BlCLagMaster, SubSolverOracle),
    ("simple",            BlC(big_m=:auto, follower=:mibs),   BlCLagMaster, SubSolverMiBS),
    ("simple",            StrongDuality(),                    MIPMaster,    nothing),
    ("simple",            MibS(),                             MibSMaster,   nothing),
]

_compile(model, solver) = JuBiC.compile(model, solver, check_compatibility(model, solver), GurobiSolver())

_solver_label(s) = s isa BlC ? "BlC(big_m = :$(s.big_m), follower = :$(s.follower))" : string(nameof(typeof(s)))

_solver_name(config) = config["solver"] * (haskey(config, "big_m") ? " (big_m = $(config["big_m"]))" : "")

"""One solver configuration: the parameter type and every listed parameter field."""
function test_parameter_case(config, param_type, fields)
    model = interface_model_variant("big_m")
    solver = solver_from_config(config)
    params = JuBiC._solver_params(solver, GurobiSolver(), "run_folder", JuBiC.RunStats(), check_compatibility(model, solver))
    checks = Pair{String,Bool}["parameter type $(param_type)" => params isa param_type,
                               "output folder" => params isa param_type && params.output_folder_path == "run_folder"]
    if params isa param_type
        append!(checks, ["$(field) = $(value)" => getfield(params, field) == value for (field, value) in pairs(fields)])
    end
    @test failed_checks(checks...) == String[]
end

function test_configuration_handling()
    register_solver!("GBC-fast", (; kwargs...) -> GBC(; time_limit=1.0, kwargs...))
    @test failed_checks(
        "missing solver name rejected" => throws(ArgumentError, () -> solver_from_config(Dict("time_limit" => 1.0))),
        "unknown solver rejected" => throws(ArgumentError, () -> solver_from_config(Dict("solver" => "NoSuchSolver"))),
        "invalid value rejected" => throws(ArgumentError, () -> solver_from_config(Dict("solver" => "GBC", "pareto" => "sometimes"))),
        "registered solver" => solver_from_config(Dict("solver" => "GBC-fast")).time_limit == 1.0,
        "write_logs" => JuBiC._new_stats(OutputOptions(write_logs=true)).data["enable_output_logs"]) == String[]
end

"""One model and solver: compatible, and compiled to the expected master and subsolver types."""
function test_instance_case(name, solver, master_type, sub_type)
    model = interface_model_variant(name)
    report = check_compatibility(model, solver)
    compiled = JuBiC.is_compatible(report) ? JuBiC.compile(model, solver, report, GurobiSolver()) : nothing
    @test failed_checks(
        "compatible" => JuBiC.is_compatible(report),
        "master $(master_type)" => !isnothing(compiled) && compiled.instance.master isa master_type,
        "subsolver $(sub_type)" => isnothing(sub_type) || (!isnothing(compiled) && only(compiled.instance.subproblems) isa sub_type)) == String[]
end

function test_instance_details()
    sub = only(_compile(interface_model_variant("bilevel_subsolver"), GBC(big_m_with_lc=true)).instance.subproblems)
    model, x, y = build_interface_simple_bilevel()
    @objective(Upper(model), Min, 5 + x[1] - x[2] + 10 * y[2])
    @test failed_checks(
        "GBC partial decomposition adds the follower relaxation" =>
            !isnothing(_compile(interface_model_variant("simple"), GBC()).instance.master.partial_decomposition),
        "GBC without partial decomposition" =>
            isnothing(_compile(interface_model_variant("simple"), GBC(partial_decomposition=false)).instance.master.partial_decomposition),
        "GBC big_m_with_lc: JuMP model and custom bilevel subsolver" => !isnothing(sub.oracle) && !isnothing(sub.bilevel_oracle),
        "MibS: objective constant as offset" => _compile(model, MibS()).objective_offset == 5.0) == String[]
end

"""
BlC forms its cuts over all resources. In the facility example, customer 2 is
linked to facilities 2 and 3 only. Its subproblem gets a linking variable for
facility 1 that is fixed to 0, its big-M for facility 1 is 0, and its custom
bilevel subsolver is only asked about facilities 2 and 3.
"""
function test_follower_specific_resources()
    compiled = _compile(interface_model_variant("partial_resources"), BlC(big_m=:user))
    master = compiled.instance.master
    customer2 = only(s for s in compiled.instance.subproblems if s.name == "Customer2")

    model, x, y1, y2, F1, F2 = build_interface_facility_example(customer2_facilities=2:3)
    set_bilevel_subsolver(F1, facility_bilevel_oracle([1, 2, 3], 1:3))
    set_bilevel_subsolver(F2, facility_bilevel_oracle([3, 2, 1], 2:3))  # errors on a query with facility 1
    auto = _compile(model, BlC(big_m=:auto))
    query = FollowerQuery{Int}(-1.0, 0.0, Dict(a => 0.0 for a in 1:3), Dict(a => true for a in 1:3), 10.0)
    response = only(s for s in auto.instance.subproblems if s.name == "Customer2").bilevel_oracle(query)
    @test failed_checks(
        "all subproblems over facilities 1:3" => all(sub.A == [1, 2, 3] for sub in compiled.instance.subproblems),
        "linking variable of facility 1 fixed to 0" => upper_bound(customer2.y_vars[1]) == 0.0,
        "big-M 0 for facility 1, user value otherwise" => master.big_m(1, "Customer2") == 0.0 && master.big_m(2, "Customer2") == 10.0,
        "custom subsolver sees only its facilities" => response.feasible && response.used[1] == 0.0) == String[]
end

"""
One GBC solve of the simple example written as maximization with a constant
(optimum 5 - 1 = 4): status, objective, variable values, statistics and output
are reported in terms of the user's model, which is not modified.
"""
function test_result_mapping()
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "Sub0")
    @variable(F, y[1:2], Bin)
    @constraint(F, y[1] == 1)
    @objective(F, Max, y[1] + y[2])
    @linking(F, [a in 1:2], y[a] <= x[a])
    @objective(Upper(model), Max, 5 - x[1] + x[2] - 10 * y[2])

    before = (selected_solver(model) isa GBC, termination_status(model) == MOI.OPTIMIZE_NOT_CALLED)
    folder = JuBiC.repo_local_tempdir("tests", "interface"; prefix="mapping")
    set_solver(model, GBC(time_limit=60.0, threads_master=1, threads_sub=1, output=OutputOptions(folder=folder, write_logs=true)))
    nvars = (num_variables(model.leader), num_variables(F.data.model))
    result = optimize!(model)
    @test failed_checks(
        "default solver GBC, not optimized before" => all(before),
        "status OPTIMAL" => result.solver == "GBC" && termination_status(model) == MOI.OPTIMAL,
        "objective with sense and constant" => isapprox(objective_value(model), 4; atol=GBC_TEST_OBJ_ATOL),
        "leader values" => round.(value(model, x)) == [1.0, 0.0],
        "follower values (optimistic response)" => value(model, y) ≈ [1.0, 0.0],
        "value of an expression" => isapprox(value(model, 5 - x[1] + x[2] - 10 * y[2]), 4; atol=1e-6),
        "statistics and solve time" => solver_statistics(model).data["Solver"] == "GBCSolver" && isfinite(solve_time(model)),
        "output folder" => result.output_folder == folder && isfile(joinpath(folder, "master.lp")),
        "user model not modified" => (num_variables(model.leader), num_variables(F.data.model)) == nvars) == String[]
end

"""
General linking constraints (the scaled and the aggregated example) with each
solver: rejected by BlC; transformed and solved to the optimum by GBC and
StrongDuality, with the user's model unchanged.
"""
function test_general_linking_solve(kind, optimum, x_opt, solver)
    model, x, y = build_interface_general_linking(kind)
    set_big_m(Follower(model, "Sub0"), a -> 100.0)
    nvars = num_variables(Follower(model, "Sub0").data.model)
    result = optimize!(model, solver)
    if solver isa BlC
        @test failed_checks(
            "INVALID_MODEL" => result.status == MOI.INVALID_MODEL,
            "issue :general_linking" => :general_linking in [i.code for i in compatibility_report(model).issues]) == String[]
    else
        @test failed_checks(
            "OPTIMAL" => result.status == MOI.OPTIMAL,
            "objective $(optimum)" => result.status == MOI.OPTIMAL && isapprox(objective_value(model), optimum; atol=GBC_TEST_OBJ_ATOL),
            "leader values $(x_opt)" => result.status == MOI.OPTIMAL && round.(value(model, x)) == x_opt,
            "follower values" => result.status == MOI.OPTIMAL && value(model, y) ≈ [1.0, 0.0],
            "linking transformed" => haskey(result.compatibility.decisions, :transformed_linking),
            "user model unchanged" => num_variables(Follower(model, "Sub0").data.model) == nvars &&
                                      isempty(Follower(model, "Sub0").data.resources)) == String[]
    end
end

@testset "Solver parameters: $(_solver_name(config))" for (config, param_type, fields) in PARAMETER_CASES
    test_parameter_case(config, param_type, fields)
end
@testset "Solver configurations" begin test_configuration_handling() end
@testset "Compiled instance: $(name) with $(_solver_label(solver))" for (name, solver, master_type, sub_type) in INSTANCE_CASES
    test_instance_case(name, solver, master_type, sub_type)
end
@testset "Compiled instance details" begin test_instance_details() end
@testset "General linking ($(kind)) with $(_solver_label(solver))" for (kind, optimum, x_opt) in ((:scaled, 1.0, [1.0, 0.0]), (:aggregated, -1.0, [0.0, 1.0])),
        solver in (BlC(big_m=:user), GBC(time_limit=60.0, threads_master=1, threads_sub=1), StrongDuality(time_limit=60.0, threads=1))
    test_general_linking_solve(kind, optimum, x_opt, solver)
end
@testset "Follower-specific resource sets" begin test_follower_specific_resources() end
@testset "Results" begin test_result_mapping() end
