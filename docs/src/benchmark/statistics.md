# Collected Statistics

Every solve collects statistics in a `RunStats` object, a dictionary
`stats.data` from names to values. They are returned by

- `solver_statistics(model)` in the [Interface](../interface/results.md),
- `solve_instance!(instance, params)` in the [Core](../core/overview.md),
- and as columns of `batch_summary.csv` in
  [batch experiments](../interface/experiments.md).

This page lists the statistics by solver. Times are in seconds.

## Common statistics

All solvers collect the following statistics.

| Name | Description |
|---|---|
| `Solver` | Name of the solver that ran, see the solver sections below |
| `time_limit` | Time limit of the run |
| `Opt` | Objective value of the best solution found; missing if no solution was found |
| `runtime` | Solve time of the master problem (MibS: wall-clock time reported by MibS) |
| `gap` | Relative optimality gap at the end of the run (MibS: in percent) |
| `BNodes` | Number of branch-and-bound nodes |
| `enable_output_logs` | Whether output files were written |

`Opt` is the objective of the minimization problem solved by the Core solver.
The Interface's `objective_value(model)` converts it back to the sense and the
constant of the user's objective.

Except for MibS, the solvers also collect

| Name | Description |
|---|---|
| `Opt_status` | Status label of the run, mapped to a MathOptInterface status by `termination_status(stats)`; see [Numerics and Status Codes](../core/numerics_and_status.md) |
| `threads_master_used` | Threads of the master problem |

## Decomposition solvers

`GBC` and `BlC` (with user or automatic big-M values) additionally collect

| Name | Description |
|---|---|
| `NSub` | Number of followers |
| `SepaTime` | Total time spent in the separation callback |
| `threads_sub_con_used` | Threads of each follower subproblem |
| `parallel_separation` | Whether the followers were separated in parallel |
| `parallel_subsolvers_requested` | Requested number of workers (only with parallel separation) |
| `parallel_thread_budget_requested` | Requested total number of threads, see [Parallelization](../interface/parallelization.md) (only with parallel separation) |

### GBC

| Name | Description |
|---|---|
| `Solver` | `GBCSolver`, or `GBCLagSolver` with `big_m_with_lc = true` |
| `GBCStatus` | GBC-specific status if the run was interrupted, for example `Timeout`, `Timeout_Submodel`, `Terminate`, or a numerical status ending in `_Numerics` |
| `NFeasCuts` | Number of feasibility cuts |
| `NOptCuts` | Number of optimality cuts |
| `BlCLagCuts` | Number of additional Benders-like cuts (only with `big_m_with_lc = true`) |
| `NBigMlagCuts` | Number of Lagrangian cuts computed to strengthen the big-M coefficients (only with `big_m_with_lc = true`) |
| `SepaTimeCut` | Time spent generating cuts, part of `SepaTime` |
| `runtime_preprocessingGBC` | Time to build the cut-generating LPs before the master solve, not part of `runtime` |
| `ConnectorLPTimeLP` | Time spent solving the cut-generating LPs, outside a separate Pareto phase |
| `ConnectorLPTimePricing` | Time spent in follower solves while generating cuts, outside a separate Pareto phase |
| `ConnectorParetoStep` | How the [Pareto step](../core/connector/index.md#Pareto-Optimal-Cuts) runs: `"none"`; `"hierarchical"` (dual connector with Gurobi and `PARETO_OPTIMALITY_ONLY`: a second objective in the same LP solves, so its time is part of `ConnectorLPTimeLP` and `ConnectorLPTimePricing`); `"separate phase"`; or `"minimal cover"` (combinatorial connector, not timed separately) |
| `ConnectorLPTimeParetoDual`, `ConnectorLPTimeParetoPrimal` | Time of the separate Pareto phase of the dual connector (`PARETO_CORE_POINT`, or `PARETO_OPTIMALITY_ONLY` without Gurobi) and of the primal connector |
| `ConnectorLPTimeParetoBlC` | Time of the Pareto phase of the Benders-like coefficient LP (only with `big_m_with_lc = true`) |
| `ConnectorLPTimeTotal` | Sum of the times above |
| `ConnectorLPIterations` | Number of iterations of the cut-generating LPs |
| `parallel_connector_workers_used` | Number of workers used |
| `NOptCutValidationWarnings` | Number of optimality cuts that did not reproduce the follower value at the current leader solution (numerical warning) |
| `OptCutValidationUsers` | Followers whose cuts caused these warnings |

### BlC with user big-M values

| Name | Description |
|---|---|
| `Solver` | `BlCSolver` |
| `BlCStatus` | BlC-specific status if the run was interrupted: `Timeout_Submodel` or `Terminate` |
| `BlCuts` | Number of Benders-like cuts |
| `integer_obj` | Value of the parameter `integer_objective` |
| `parallel_subsolver_workers_used` | Number of workers used |

### BlC with automatic big-M values

| Name | Description |
|---|---|
| `Solver` | `BlCLagSolver` |
| `BlCLagStatus` | Status if the run was interrupted: `Timeout_Subsolver`, `Terminate_MibS`, or `Terminate` |
| `BlCLagCuts` | Number of Benders-like cuts |
| `SepaTimeCut` | Time spent generating cuts, part of `SepaTime` |
| `runtime_preprocessingGBC` | Time to build the cut-generating LPs before the master solve, not part of `runtime` |
| `parallel_subsolver_workers_used` | Number of workers used |

## MibS

| Name | Description |
|---|---|
| `Solver` | `MibSSolver` |
| `MibSStatus` | `Optimal`, `NoOptimalSolution`, `Timeout`, or `Error` |
| `MibSExecution` | How MibS was called |
| `Error` | Error message if MibS failed |

`runtime`, `gap`, and `BNodes` are read from the MibS log and are missing if the
log does not contain them.

## StrongDuality

`StrongDuality` solves one MIP and only collects the common statistics, with
`Solver` set to `MIPSolver`.
