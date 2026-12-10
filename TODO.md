# JuBiC TODO

Open work collected for later. Numerical issues are deliberately gathered here
so they can be addressed together in one consistent pass rather than as
individual hotfixes.

## Roadmap (moved from the former Development docs section)

- [ ] Sort the source files into one folder per component and move Networks from
  `examples/HNDP/` into the package.
- [ ] Load Gurobi and MibS as package extensions, so that `using JuBiC` needs no
  Gurobi license.
- [ ] Solver wrappers for MIP solvers other than Gurobi.
- [ ] Build a `JuBiCModel` from an existing `BilevelJuMP.BilevelModel`.
- [ ] Hybrid models: choose the solution method for each follower dynamically
  (e.g. strong duality, path reformulation, or decomposition with BlC/GBC),
  instead of one method for all followers. The former Core hybrid path models
  (path formulation for enumerated users, strong-duality or BlC fallback for the
  others) were removed and remain in the git history.
- [ ] Networks: GBC on the arc model of layered instances with negative risk
  (`competition_sioux_falls_layered_neg_sp_b0.8_B10_U2_S0` of
  `hndp_experiments_example.json`) adds no cut in 600 s, with and without
  partial decomposition, and warns about a subproblem timeout. Suspected cause:
  with negative leader costs, the separation objective `g c + r + k y` can be
  negative on cycles, which the arc-flow formulation allows. BlC, StrongDuality,
  and GBC on the path model solve the instance in under 2 s.

## Numerics (to be addressed together)

- [ ] **GBC optimality cut: constant snapped, big-M coefficient ξ not.**
  In `build_opt_cut` (`src/model_structs/connector_lp.jl`),
  `_adjust_optcut_constant` snaps the cut constant `s − optL2·g` to
  `optL2_risk`, while `_compute_opt_cut_bound_coefficient` computes ξ from the
  raw `s`, `g`. With Pareto refinement (band tolerance 1e-4) and
  `integer_obj = false`, the cut can be about 1e-4 too strong where ξ is active:
  - the objective is slightly inflated (1.0001 instead of 1; −6.9998 instead of
    −7 on an HNDP toy instance);
  - with an equality-linked partial decomposition
    (`subObj == r(y_relaxed)`, as in the former HNDP Core GBC builder) the optimal leader
    decision can become infeasible (getting-started example: 10 instead of 1).

  Workaround for now: `integer_obj = true` (Interface: `GBC(integer_objective = true)`),
  which the HNDP tests use.
  Reproduction, trace and fix suggestions:
  [docs/design/gbc_cut_constant_note.md](docs/design/gbc_cut_constant_note.md).
- [ ] Hard-coded tolerances in subsolvers and connector LPs (e.g. `obj_tolerance`,
  `var_non_zero_tolerance`, `num_tol` in `_adjust_optcut_constant`) should become
  documented solver parameters or shared constants.
- [ ] Review whether partial decompositions in the HNDP builders should link the
  relaxation with `subObj >= r(y_relaxed)` instead of `==` (the Interface already uses `>=`).

## Interface

- [ ] Importer for existing `BilevelJuMP.BilevelModel`s (automatic follower detection).
- [x] Export to `BilevelJuMP.BilevelModel` (`to_bileveljump`).
- [ ] Report the MibS aux row numbering (`>=` before `<=`, while MOI's MPS writer lists `<=` first)
  upstream to BilevelJuMP.
- [x] Reading and writing BOBILib (MPS/AUX) files for a `JuBiCModel` (`read_bobilib`, `write_bobilib`).
- [ ] `read_bobilib`: split a lower level whose constraints decompose into independent blocks into
  several followers; read a `@OBJSENSE` entry of AUX files (currently minimization is assumed);
  test on a larger set of BOBILib instances.
- [x] General linking constraints: stored as written, transformed when compiling for GBC and
  StrongDuality, documented on the Linking and Transformation of Linking Constraints pages;
  `read_bobilib` stores follower rows with leader variables as general linking constraints.
- [x] Coupling constraints (`@coupling`): supported by BlC (in the high-point relaxation),
  StrongDuality, and MibS.
- [ ] GBC with coupling constraints: check whether the GBC cuts stay valid when the optimistic
  selection includes coupling constraints (with follower copies `z = x`), and how to handle coupling
  constraints across several followers.
- [x] MibS: allow integer variables in linking constraints (`:nonbinary_linking` only for GBC, BlC
  and StrongDuality).
- [x] Custom subsolver errors under BlC with automatic big-M end with `OTHER_ERROR`, but the error
  message is not passed to `JuBiCResult.error` (fixed: solvers store it under the stats key `"Error"`).
- [ ] Built-in bilevel subsolver choice for `GBC(big_m_with_lc = true)` (currently only custom bilevel subsolvers).
- [x] Verify the MibS and `BlC(follower = :mibs)` compile paths on a machine with a working MibS
  (including the objective-constant offset for MibS).
- [ ] `StrongDuality` (replaces `CompactMIP` in the Interface) is experimental: test it on larger
  instances (e.g. HNDP, compared with the HNDP-specific strong-duality model) and decide whether
  `product = :indicator` should stay the default.

## Tests

- [ ] Before the v0.7 release: add regression tests on larger instances (more resources and
  followers, e.g. BOBILib and hazmat network design instances) for every solver. The current
  test instances have 1 to 3 resources.

## Restructuring

- [ ] Refactor the Core documentation and explain the solvers in more detail, in particular the
  advanced subsolver options that the Interface pages only point to (bilevel subsolvers,
  `GBC(big_m_with_lc = true)`, the subsolver interface).

- [ ] Move source files into the block structure (Core, AddOn, Interface, Benchmark, Networks).
- [ ] Build the Benchmark runner on the Interface solver registry (`solver_from_config`).
- [ ] Rewrite the HNDP builders on top of the Interface (`Networks.build_model`).
- [x] Before merging: switch the install instructions in the docs from `rev="interface"` to the release branch.
