# JuBiC TODO

Open work collected for later. Numerical issues are deliberately gathered here
so they can be addressed together in one consistent pass rather than as
individual hotfixes.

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
    (`subObj == r(y_relaxed)`, as in `build_hndp_gbc_instance`) the optimal leader
    decision can become infeasible (getting-started example: 10 instead of 1).

  Workaround for now: `integer_obj = true` (Interface: `GBC(integer_objective = true)`),
  which the HNDP tests and the HNDP experiment runner use by default.
  Reproduction, trace and fix suggestions:
  [docs/design/gbc_cut_constant_note.md](docs/design/gbc_cut_constant_note.md).
- [ ] Hard-coded tolerances in subsolvers and connector LPs (e.g. `obj_tolerance`,
  `var_non_zero_tolerance`, `num_tol` in `_adjust_optcut_constant`) should become
  documented solver parameters or shared constants.
- [ ] Review whether partial decompositions in the HNDP builders should link the
  relaxation with `subObj >= r(y_relaxed)` instead of `==` (the Interface already uses `>=`).

## Interface

- [ ] Importer for existing `BilevelJuMP.BilevelModel`s (automatic follower detection).
- [x] Reading and writing BOBILib (MPS/AUX) files for a `JuBiCModel` (`read_bobilib`, `write_bobilib`).
- [ ] `read_bobilib`: split a lower level whose constraints decompose into independent blocks into
  several followers; read a `@OBJSENSE` entry of AUX files (currently minimization is assumed);
  test on a larger set of BOBILib instances.
- [ ] Built-in bilevel subsolver choice for `GBC(big_m_with_lc = true)` (currently only custom bilevel subsolvers).
- [ ] Verify the MibS and `BlC(follower = :mibs)` compile paths on a machine with a working MibS
  (including the objective-constant offset for MibS).
- [ ] `StrongDuality` (replaces `CompactMIP` in the Interface) is experimental: test it on larger
  instances (e.g. HNDP, compared with the HNDP-specific strong-duality model) and decide whether
  `product = :indicator` should stay the default.

## Restructuring

- [ ] Refactor the Core documentation and explain the solvers in more detail, in particular the
  advanced subsolver options that the Interface pages only point to (bilevel subsolvers,
  `GBC(big_m_with_lc = true)`, the subsolver interface).

- [ ] Move source files into the block structure (Core, AddOn, Interface, Benchmark, Networks).
- [ ] Build the Benchmark runner on the Interface solver registry (`solver_from_config`).
- [ ] Rewrite the HNDP builders on top of the Interface (`Networks.build_model`).
- [ ] Before merging: switch the install instructions in the docs from `rev="interface"` to the release branch.
