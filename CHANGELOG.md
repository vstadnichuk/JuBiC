# Changelog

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
