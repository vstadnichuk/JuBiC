# Core Overview: Instances, Masters, and Subsolvers

This page describes the objects JuBiC's Core solvers work on. With the [Interface](../interface/getting_started.md) you rarely build them yourself: they are what `optimize!` compiles a `JuBiCModel` into.

The central idea is that JuBiC does not ask for one universal bilevel model representation for every algorithm. Instead, it provides a small set of wrapper objects that match different solver ideas.

## Why JuBiC Uses Explicit Wrapper Objects

Several JuBiC solvers are decomposition-based. In those methods, the first level and the follower problems play different algorithmic roles:

- the first level is handled by a master problem,
- the followers are handled through one or more subproblems,
- and the solver exchanges information between them through cuts.

Not every solver in JuBiC uses decomposition, but this master/subproblem view is the main organizational idea of the package.

## Technical Structure: `Instance`, `Master`, `SubSolver`, and Parameters

At the technical level, a solve consists of

- one master wrapper, which stores the first-level representation used by the
  selected solver,
- zero or more subsolver wrappers, which store the follower-side models or
  algorithms,
- one solver-specific parameter object, which defines how the solver behaves,
  for example the MIP solver wrapper, the output and the time limit.

The master and the subsolvers are collected in an `Instance`:
`Instance(master, [sub1, sub2, ...])` for decomposition-based solvers and
`Instance(master, nothing)` for direct solver routes without subproblems. The
common solve interface takes the instance and the parameters:

```julia
stats = solve_instance!(instance, params)
```

The exact parameter type depends on the solver route, for example `GBCparam`,
`BLCparam`, `BlCLagparam`, `MIPparam`, or `MibSparam`.

## Solver Families and Their Modeling View

At a high level, the included solvers can be grouped as follows.

### Decomposition Solvers

- [`GBC`](../core/gbc.md)
  - Uses logic-based Benders cuts in the natural space of the first-level variables.
  - Modeled with `Master` plus follower subsolvers.

- [`BlC`](../core/blc.md)
  - Uses a high-point relaxation and follower subproblems.
  - The user provides the big-M values used in the Benders-like cuts.
  - Modeled with `BlCMaster` plus follower subsolvers.

- [`BlCLag`](../core/blc_lag.md)
  - Uses the `BlC` structure, but tries to generate big-M information from the given problem structure.
  - Modeled with `BlCLagMaster` plus bilevel-capable follower subsolvers.

### Single-Model Solver Routes

- [Compact MIP wrapper](../addon/mip.md)
  - This is JuBiC's generic wrapper for solving compact MIP models directly.
  - Modeled with `MIPMaster`.

- [Direct `MiBS`](../addon/mibs.md)
  - JuBiC provides a direct wrapper for [`MiBS`](https://github.com/coin-or/MibS).
  - Built around [`BilevelJuMP`](https://joaquimg.github.io/BilevelJuMP.jl/stable/) and modeled with `MibSMaster`.

So the wrapper you choose is tightly connected to the algorithm you intend to run.

Each solver family also has an associated parameter object. The wrapper defines
the mathematical model representation; the parameter object defines the runtime
behavior of the algorithm.

## Master Wrappers

JuBiC provides several master-side wrapper types. Their fields and intended use are documented on the solver pages.

Decomposition solver wrappers:

- [`Master` for `GBC`](../core/gbc.md)
- [`BlCMaster` for `BlC`](../core/blc.md)
- [`BlCLagMaster` for `BlCLag`](../core/blc_lag.md)

Single-model solver wrappers:

- [`MIPMaster` for the compact MIP wrapper](../addon/mip.md)
- [`MibSMaster` for the direct `MiBS` wrapper](../addon/mibs.md)

## Subsolver Wrappers

All JuBiC follower-side wrappers inherit from the abstract type `SubSolver`.

The required interface is documented in [Abstract Subsolver Interface](../core/subsolvers.md). Built-in subsolvers are grouped by whether the follower oracle itself needs to solve a bilevel problem.

Non-bilevel subsolvers:

- [`SubSolverJuMP`](../core/subsolver_jump.md)
  - Generic JuMP-based follower wrapper for single-level follower solves.
- [`AStarSolver`](../core/astar.md)
  - Labeling / A*-style follower oracle for shortest-path type problems.

Bilevel-capable subsolvers:

- [`SubSolverBlCJuMP`](../core/subsolver_blc_jump.md)
  - Generic JuMP-based follower wrapper where the follower problem is modeled as JuMP model.
- [`SubSolverMiBS`](../addon/subsolver_mibs.md)
  - File-based follower wrapper that delegates bilevel subproblem solves to `MiBS`.

## MIP Solver

Most JuBiC routines rely on a MIP solver. The direct `MiBS` wrapper is
currently the main exception, because the full bilevel solve is delegated to
`MiBS`.

Many MIP solvers are available, and JuBiC aims to be compatible with as many
of them as possible. To this end, JuBiC builds on
[JuMP's solver-independent callbacks](https://jump.dev/JuMP.jl/stable/manual/callbacks/)
and represents the functions it needs from a MIP solver by a **solver
wrapper**, a subtype of [`SolverWrapper`](../core/api.md). If you implement a
solver wrapper for a MIP solver, you can use that solver throughout JuBiC,
including the Interface.

Currently, JuBiC has a single wrapper, `GurobiSolver`, for Gurobi. This has
historical reasons: when JuBiC was started, Gurobi was the state-of-the-art
solver supporting solver-independent callbacks, and the wrappers have not been
extended since. If you would like to use another MIP solver, you can implement
a wrapper yourself or [contact us](../index.md#Contact).

## Statistics and Experiment Output

`solve_instance!` returns a `RunStats` object. It stores the main status, objective value, runtime, and solver-specific statistics collected during the solve.

JuBiC also provides benchmark pipeline utilities for automated experiment runs. These pipelines execute generated instances through the same solver interface and write collected statistics to CSV files. The HNDP documentation shows this workflow in more detail in [HNDP Benchmark Pipeline](../networks/benchmarks.md).

## Typical Decomposition Build Pattern

A generic decomposition-based workflow looks like this (see the
[Expert API](expert_api.md) for the complete facility example):

```julia
master = Master(master_model, A, xdict, ["Customer1", "Customer2"])
sub1 = SubSolverJuMP("Customer1", follower_model1, A, y1, leader_term1, follower_obj1)
sub2 = SubSolverJuMP("Customer2", follower_model2, A, y2, leader_term2, follower_obj2)
instance = Instance(master, [sub1, sub2])
params = GBCparam(GurobiSolver(), false, outdir, "lp", PARETO_OPTIMALITY_ONLY, 60.0)
stats = solve_instance!(instance, params)
```
