# Changelog

## 0.7.3

### Major changes

- **New solver `BVH`:** the Benders subproblem decomposition of Byeon and Van
  Hentenryck (arXiv:1902.04375) for followers that are linear programs with
  binary leader variables in their linking constraints. For each leader
  decision, BVH solves the followers and a response problem, and adds a stable
  optimality cut on one variable `t` per subsolver in a lazy constraint
  callback.
  - Without dual bounds, the cut has a no-good term with an upper bound `M_k`
    on the follower value, computed from the follower LP.
  - With dual bounds (`set_big_m`, only `y <= x` links), BVH uses the classical
    dualized cut: the master holds the follower's LP dual with
    McCormick-linearized products and needs no no-good term (stat
    `BVHDualBoundFollowers`). Followers with and without dual bounds can be
    mixed.
  - Followers that share coupling constraints are merged into one subsolver.
  - Settings: `partial_decomposition` (follower constraints in the initial
    master), `parallel_separation`, `parallel_subsolvers`, and
    `pareto = :none | :core_point | :coefficients` (Pareto cuts in the form of
    Papadakos, 2008). `set_follower_bound` gives the upper bound `M_k`
    on a follower's objective for the no-good form.
  - New AddOn page and Interface section in the documentation.
- **Pareto-optimal cuts of the LP connectors (GBC):** the dual and primal
  connectors use one Magnanti–Wong step: among the optimal connector points
  (within `pareto_band_tolerance`), maximize the value of the optimality cut
  at a reference point. The settings differ only in its weights.
  - `PARETO_OPTIMALITY_ONLY`: the existing heuristic (small coefficients);
    with Gurobi, the dual connector still solves it as a hierarchical
    objective.
  - New `PARETO_CORE_POINT` (`"Core"` in configuration files): the core point
    of Papadakos (2008), moved toward each accepted master solution. The
    combinatorial connector uses its minimal cover for both settings.
  - The primal connector solves the LP dual of the same step.

### Smaller changes

- **Separation timeout (GBC, BVH):** both solvers handle a candidate whose
  separation does not finish in time in the same way: they add no cut for it,
  stop the master and report the best master solution whose subproblems were
  all separated (shared code in `verified_incumbent.jl`). After such a
  timeout, an optimal master is no longer reported as optimal. GBC with
  `PARETO_CORE_POINT` moves the core point only if neither an optimality nor a
  BlC cut was added.
- **Statistics:** the Pareto time is reported per connector:
  `ConnectorLPTimeParetoDual`, `ConnectorLPTimeParetoPrimal` and
  `ConnectorLPTimeParetoBlC` (replacing `ConnectorLPTimePareto`). The new stat
  `ConnectorParetoStep` states how the Pareto step runs (`"none"`,
  `"hierarchical"`, `"separate phase"`, `"minimal cover"`); the hierarchical
  step is timed within `ConnectorLPTimeLP`.
- **Documentation:** the dual connector page defines the general Pareto step
  and its two weight choices; the primal page gives its dual with general
  weights.

## 0.7.2

### Major changes

- **New connector LP solvers (GBC):** `GBC(connector = ...)` selects how the
  connector LP of each follower is solved.
  - `:dual` (default): the connector LP itself, with row generation.
  - `:primal`: its Dantzig-Wolfe reformulation with column generation. The
    cut is read from the duals; Pareto-optimal cuts come from the dualized
    Pareto LP, feasibility cuts a variant of Farkas pricing.
  - `:combinatorial`: no LP solver. θ and g in closed form from the pool of
    follower solutions, k from a greedy cover (with a minimality pass for
    Pareto cuts), priced with the subsolver's `separation!`. With
    `combinatorial_cover = :incremental` (default), the cover is kept between
    rounds while `s` and `g` do not change; `:rebuild` recomputes it in every
    round.
- **Numerical fix of the dual connector LP (GBC):** on non-zero-sum BOBILib
  instances (e.g. `imkp/pet2.dat-0`), `g` reached the `infinity` bound, the
  connector values reached about 1e13, and GBC returned invalid cuts.
  - Now the connector LP has no bounds on `s` and `g`. The row of the follower
    optimum for the current leader decision is added before the first solve
    to make it bounded.
  - Pareto-optimal cuts use a hierarchical objective with Gurobi.
  - Feasibility cuts come from an unbounded ray, priced with leader weight 0.
  - Follower and leader values of follower solutions in connector rows and
    columns (GBC and BlC) are no longer rounded to 4 digits. With
    `integer_objective = true`, they are rounded to the nearest integer if
    within 1e-4 of it; otherwise they are kept and a warning is logged.
  - The connector's Gurobi settings are set again after the connector is
    bound to its worker environment (`set_optimizer` dropped them).
- **Time limit (GBC):** GBC no longer skips the separation of master
  candidates in the last second, which made the master accept them
  unseparated. Separation may run up to 2 s past the time limit; a subproblem
  that does not finish by then ends the run with `Timeout_Submodel`. GBC then
  reports the best master solution whose subproblems were all separated, with
  its true objective and the gap to the master bound, or no solution if there
  is none (stat `UnverifiedIncumbent`).
- **Bug fix:** `round_master_solution` rounds in place. Before, the callers of
  GBC, BlC and BlC-Lag ignored its result, so cut caches were keyed by
  unrounded linking values.

### Smaller changes

- **Subsolver API:** the pricing function is
  `separation!(sub, sval, gvals, leader_weight, kvals, params, time_limit)`
  with `leader_weight` 0 or 1. The form without `leader_weight` is still
  accepted for leader weight 1. `supports_zero_leader_weight(sub)` (JuMP,
  BlC-JuMP, MibS: `true`; A*: `false`; default `false`) decides whether
  feasibility cuts use leader weight 0 or a bounded connector LP. In the
  Interface, custom subsolvers receive feasibility-cut queries with
  `leader_weight = 0`; `set_subsolver(F, f; zero_leader_weight = false)` opts
  out (used for the HNDP A* subsolver).
- **Pareto settings:** Pareto refinement of feasibility cuts is removed. The
  settings are `PARETO_NONE` and `PARETO_OPTIMALITY_ONLY`; the legacy
  `PARETO_OPTIMALITY_AND_FEASIBILITY` acts as `PARETO_OPTIMALITY_ONLY` and
  gives a warning (GBC and BlC with automatic big-M).
- **Documentation:** a Connector LP section with a framework page and one page
  per connector (dual, primal, combinatorial); the GBC page states the cuts,
  and the numerics page describes the current safeguards and the time-limit
  handling.

## 0.7.1

- **Interface:** `to_bileveljump(model)` converts a `JuBiCModel` into a
  `BilevelJuMP.BilevelModel` and returns a map (`BilevelJuMPMap`) from the
  model's variables and constraints to the converted ones, so BilevelJuMP's
  functions can be used on the model.

## 0.7.0 (Released)

### Major changes

- **Interface:** bilevel problems are modeled with JuMP syntax (`JuBiCModel`,
  `Upper`, `Follower`/`Lower`, `@variable`, `@constraint`, `@objective`) and
  solved with `optimize!` using `GBC()` (default), `BlC()`, `StrongDuality()`, or
  `MibS()`.
  - Linking is declared with `@linking`/`add_linking!`. General linking
    constraints (`add_linking_constraint!`) are transformed exactly into the
    basic form for GBC, BlC, and StrongDuality.
  - Coupling constraints are declared with `@coupling`.
  - A compatibility check (`check_compatibility`) reports issues and decisions
    instead of failing inside a solver.
  - Model parameters (`set_big_m`, `set_subsolver`, `set_bilevel_subsolver`)
    are separated from solver parameters (keyword arguments of the solver
    objects, or `solver_from_config` for configuration files).
  - Results are reported in terms of the user's model (`objective_value`,
    `value`, MathOptInterface termination statuses).
  - Custom follower subsolvers answer `FollowerQuery`s with a
    `FollowerResponse` (`SubSolverOracle`).
  - BOBILib files are read and written (`read_bobilib`, `write_bobilib`).
  - Batch experiments run with `run_experiments(models, solvers; folder)`, with
    a CSV row after every run and resumption of interrupted batches.
- **Networks:** the network design code is refactored around the Interface.
  - One instance generator, `generate_network_instance(spec)`, with four
    components: underlying network (bundled networks, TNTP files, layer
    graphs), sign of the leader objective, routing problem of the followers,
    and decision arcs with budget. Configurations with list-valued parameters
    describe sets of instances.
  - The bilevel model is built in Interface syntax in the arc formulation
    (`build_hndp_model`) and the path formulation (`build_hndp_path_model`).
    The A* search is available as a custom subsolver
    (`hndp_astar_subsolver`, `subsolver = :astar`).
  - Batch experiments use `run_experiments` (`run_hndp_experiments.jl`).
  - Removed: the former generator families, the multimodal generators (still
    available on the station location branch), the HNDP experiment runner with
    its plotting and post-processing scripts, the Core HNDP builders replaced by
    the Interface models, and the hybrid path models (planned as an Interface
    feature).
- **Documentation:** rewritten and organized by component: Interface, Core,
  AddOn, Benchmark, Networks, and Tests, with runnable examples.

### Smaller changes

- **Strong-duality reformulation:** the former automated strong-duality
  reformulation is refactored into the Interface solver `StrongDuality`, with
  the products of leader and dual variables as indicator constraints or with
  big-M values (`product = :big_m`).
- **Models without followers** are solved as the leader MIP (warning
  `:no_followers`).
- **Integer variables with bounds in ``[0, 1]``** count as binary in linking
  constraints.
- **BlC with follower-specific resource sets:** followers linked to only some
  resources are padded automatically.
- **Linking only via `@linking`/`add_linking!`:** plain follower constraints
  `y <= x` are reported as issue `:leader_variable_in_follower` instead of
  being interpreted as linking.
- **Statuses:** solver-specific status strings are mapped to MathOptInterface
  termination statuses, also for Core runs (`termination_status(stats)`).
- **Core batch runs:** `solve_batch!` writes its summary after every run.
- **Bug fix (BlCLag):** the cut cache stored only the cuts violated at the first
  visit of a master solution, so a later visit with different follower
  objective values could be accepted without a cut (wrong optimum). All cuts
  are now cached and re-checked.
- **Tests:** the suite is grouped by component (`core`, `parallel`, `addon`,
  `interface`, `benchmark`, `networks`), groups and single files can be
  selected, and tests that need MibS or a second thread are skipped with a
  warning. Tests with several checks report the names of the failed checks.

## 0.6.0 

Changes planned for version 0.6.0, relative to 0.5.0.

### New features and changes

- **Follower workers:** add `parallel_subsolvers` to configure follower worker
  counts independently of master and follower MIP thread limits, with thread
  capability checks and advisory warnings.
- **Cut controls:** add an explicit ConnectorLP `s` bound through
  `connector_s_bound`, integer-objective stabilization for BlC cuts, and big-M
  callbacks.
- **Branching policies:** support `default`, `linking_first`, and
  `fixed_linking_order` for GBC, BlC, and BlCLag.
- **HNDP instance generation:** add multimodal bicycle-station and transit-service
  expansion generators, grouped leader decisions and decision budgets; extend
  single-layer competition with decision-only and negative-risk options.
- **Reusable HNDP instances:** save and load complete networks as JSON, reuse
  saved instances across formulations, and resume eligible experiment runs.
- **Experiment configuration:** accept one combined instance/model/parameter JSON
  file or the existing three-file directory format. Place the small multimodal
  and general generation configurations beside the HNDP implementation.
- **Diagnostics and solver controls:** record structured numerical diagnostics
  and detailed connector timings.
- **Cleanup:** remove legacy StochasticMultipleKnapsack and BOBILib
  examples, paper-specific manifests, seed hunts, benchmark launchers, and
  archived experiment results.
- **Documentation:** update the documentation.

### Bug fixes

- **Parallel execution:** create and assign worker-specific Gurobi environments,
  serialize concurrent master callbacks, and protect mutable connector state to
  prevent races and unsafe environment sharing.
- **Time limits:** propagate remaining runtime through connector LP solves,
  pricing, callbacks, and Pareto refinement; stop separation at the deadline and
  preserve timeout status.
- **Numerical cuts:** keep rounded follower linking values consistent with their
  objective evaluations; reconcile connector fallback values and coefficients,
  and preserve paired linking terms when constructing cuts.
- **Integer objectives:** round objective-derived values only when they are
  already close to integers, instead of promoting genuinely fractional values.
  Preserve cost-aware big-M callbacks alongside coefficient stabilization and
  validate them on real follower solutions.
- **Persistent models:** remove temporary fixing and Pareto-band constraints on
  exceptional exits and flush Gurobi model updates before reusing models.
- **Statistics and termination:** avoid double-counting connector time, retain
  recoverable incumbents after interrupted solves, distinguish numerical
  termination from timeouts, and tolerate unavailable gap/node-count attributes.
- **MiBS input:** correct MPS/name handling, validate supported follower-instance
  formats, and improve time-limit handling.
- **A* search:** correct worker/model handling and reject unsupported negative
  transition costs before search.
- **Compatibility and branching:** preserve legacy positional `BLCparam` and
  `BlCLagparam` constructors. Apply branching priorities through JuMP variable
  attributes so cached/direct models and repeated application work correctly.
- **HNDP persistence and metadata:** preserve decision groups, budgets, and absent
  weight matrices in JSON. Write format version 2 while retaining version-1
  readers; store MiBS metadata through BilevelJuMP's object dictionary.
- **Reproducibility and example inputs:** propagate connector seeds consistently,
  preserve seeded origin/destination selection, include the missing
  Friedrichshain topology input, and keep example data visible to Git.
- **Regression checks:** avoid conflicting global temporary-directory helpers
  across test suites and handle module-qualified serialized-cut type names.
