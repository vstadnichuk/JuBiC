module JuBiC

include("solvers/solver_statistics.jl")
include("solvers/solver_status.jl")
include("solvers/solver_wrapper.jl")
include("solvers/solver_parameters.jl")

include("Auxilliaries.jl")
include("utils/logging_utils.jl")

include("model_structs/sub_solver.jl")
include("model_structs/connector_lp_blc.jl")
include("model_structs/connector_lp.jl")
include("model_structs/connector_combinatorial.jl")
include("model_structs/master.jl")
include("model_structs/blc_master.jl")
include("model_structs/blc_lag_master.jl")
include("model_structs/mip_master.jl")
include("model_structs/mibs_master.jl")
include("model_structs/bvh.jl")
include("model_structs/instance.jl")
include("mibs_parser/mibs_input_reader.jl")

include("solvers/sub_solvers/sub_solver_mip.jl")
include("solvers/sub_solvers/sub_solver_blc_mip.jl")
include("solvers/sub_solvers/sub_solver_mibs.jl")
include("solvers/sub_solvers/sub_solver_oracle.jl")
include("solvers/strong_duality_wrapper.jl")
include("solvers/verified_incumbent.jl")
include("solvers/gbc_solver.jl")
include("solvers/blc_solver.jl")
include("solvers/blclag_solver.jl")
include("solvers/mip_solver.jl")
include("solvers/mibs_solver.jl")
include("solvers/bvh_solver.jl")
include("solvers/solvers.jl")
include("solvers/batch_solve.jl")
include("utils/gbc_instance_io.jl")
include("solvers/sub_solvers/labeling.jl")
include("solvers/sub_solvers/a_star_search.jl")

# JuBiC Interface: bilevel modeling on top of the solvers above
include("interface/model.jl")
include("interface/solvers.jl")
include("interface/compatibility.jl")
include("interface/bileveljump.jl")
include("interface/compile.jl")
include("interface/optimize.jl")
include("interface/io.jl")
include("interface/experiments.jl")


export Master, Instance, SubSolverJuMP, SubSolverBlCJuMP, SubSolverMiBS, BlCMaster, BlCLagMaster, MIPMaster, MibSMaster, max_threads
export extra_cuts_benderslike_JuMP
export build_strong_duality_mip_instance
export BVHMaster, SubSolverBVH, BVHparam
export GBCparam, BLCparam, BlCLagparam, MIPparam, MibSparam, SolverParam, CostStructure, AStarSolver, get_next_optimizer, new_stat!, add_stat!, get_stats, output_file_path, should_debbug_print
export GurobiSolver, SolverWrapper
export solve_instance!
export solve_batch!
export output_GBC_solver_instance, read_GBC_solver_instance
export AStarCostState, MASTER_LEVEL, SUB_PROBLEM_LEVEL, CONNECTOR_BASED
export ParetoCut, PARETO_NONE, PARETO_OPTIMALITY_ONLY, PARETO_OPTIMALITY_AND_FEASIBILITY, PARETO_CORE_POINT
# Statuses are MathOptInterface termination statuses (`termination_status(stats)` extends JuMP's function)
# Custom follower subsolvers
export SubSolverOracle, FollowerQuery, FollowerResponse, infeasible_response
# Interface
export JuBiCModel, Upper, Lower, Follower, followers, @linking, add_linking!, add_linking_constraint!, @coupling, add_coupling_constraint!
export set_big_m, set_follower_bound, set_subsolver, set_bilevel_subsolver, set_solver, selected_solver
export AbstractJuBiCSolver, GBC, BlC, MibS, StrongDuality, BVH, OutputOptions, solver_from_config, register_solver!
export check_compatibility, CompatibilityReport, CompatibilityIssue, CompatibilityStatus, COMPATIBLE, COMPATIBLE_WITH_WARNINGS, INCOMPATIBLE
export JuBiCResult, compatibility_report, solver_statistics
export read_bobilib, write_bobilib
export to_bileveljump, BilevelJuMPMap, linking_constraint
export run_experiments
export create_folder_if_not_exists, init_logging_folder, print_stats_to_csv, stats_to_dataframe, collect_all_keys, repo_root_path, scoped_local_tempdir, repo_local_tempdir

end
