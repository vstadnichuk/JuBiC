# Tests

The test suite is a component of its own. It covers all other components and
is organized by the block it tests.

## Running the tests

From the repository root (Gurobi license required):

```sh
julia --project=. test/runtests.jl                    # default groups
julia --project=. test/runtests.jl interface core     # selected groups
```

The groups are `core`, `addon`, `interface`, `benchmark`, `integration`, and
`networks`. They can also be selected with the environment variable
`JUBIC_TEST_GROUPS` (comma- or space-separated), which is useful with
`Pkg.test`.

With `JUBIC_TEST_VERBOSE=1`, the results are printed per group and per file.
All groups run inside one top-level test set, so a failing group does not stop
the remaining groups.

## Overview

The default groups contain 454 tests (version 0.7). The `networks` group is
not run by default, because it solves HNDP instances and is slow.

| Group / file | Tested solvers and features | Tests |
|---|---|---|
| **`core`** (`test/core/`) | | **119** |
| `gbc.jl` | GBC: optimality and feasibility cuts, two followers, instance input and output, numerical guards | 28 |
| `blclag.jl` | BlC with automatic big-M (BlCLag): bilevel subsolver requirement, numerical guards | 10 |
| `bilevel_subsolver.jl` | GBC and BlCLag with the bilevel JuMP subsolver | 8 |
| `oracle_subsolver.jl` | `SubSolverOracle` with GBC, BlC, and as bilevel subsolver | 38 |
| `labeling.jl` | Labeling and path enumeration of the A* subsolver | 10 |
| `status.jl` | Mapping of the solver statuses to MathOptInterface | 25 |
| **`addon`** (`test/addon/`) | | **6** |
| `mibs.jl` | MibS, directly and through the Interface | 6 |
| **`interface`** (`test/interface/`) | | **292** |
| `modeling.jl` | Levels, variables, linking, objectives, model parameters | 40 |
| `compatibility.jl` | Compatibility checks for all solvers | 74 |
| `solve.jl` | Solving with GBC, BlC, and StrongDuality; results and values | 71 |
| `custom_subsolver.jl` | Custom and bilevel subsolvers with GBC and BlC | 34 |
| `config.jl` | Solver objects and solvers from configuration data | 19 |
| `io.jl` | Reading and writing BOBILib files | 32 |
| `experiments.jl` | `run_experiments` | 22 |
| **`benchmark`** (`test/benchmark/`) | | **15** |
| `batch.jl` | Core batch runner with GBC, BlC, and BlCLag | 15 |
| **`integration`** (`test/integration/`) | | **22** |
| `integration_v06.jl` | Compatibility with v0.6: constructors, cost-aware big-M, branching priorities, parallel workers | 22 |
| **`networks`** (`examples/HNDP/`) | HNDP model generation and solves (not run by default) | – |

## MibS-dependent tests

Tests that need MibS are skipped when MibS does not work in the current
environment. This is controlled by `JUBIC_TEST_MIBS`:

| Value | Behaviour |
|---|---|
| `auto` (default) | Probe once by solving a tiny bilevel model with a 20-second limit |
| `1` | Assume MibS works and run the tests |
| `0` | Skip MibS tests |

Skipped tests are reported as *broken* in the test summary.

## Shared helpers

- `test/testutils.jl`: optimizer factory, logging folder, tolerances,
  `mibs_available()`, and the `@mibs_testset` macro.
- `test/fixtures/simple_bilevel.jl`: the toy problem as Core instances
  (GBC, BlC, BlCLag), a two-follower example, the same problems written with
  the Interface, and enumeration-based custom subsolvers.

New tests go into the folder of the component they test, and are registered in
`GROUP_FILES` in `test/runtests.jl`.