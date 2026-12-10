# Tests

There are multiple unit tests for JuBiC, testing the different components.
Run them from the repository root (Gurobi license required):

```sh
julia --project=. test/runtests.jl                            # default groups
julia --project=. test/runtests.jl core interface             # whole groups
julia --project=. test/runtests.jl core/numerics addon/mibs   # single test files
julia --project=. test/runtests.jl list                       # all tests
julia --threads 2 --project=. test/runtests.jl parallel       # parallel separation
```

The selection can also be given in the environment variable `JUBIC_TESTS`
(comma- or space-separated) or as `Pkg.test("JuBiC"; test_args=["core/gbc"])`.
With `JUBIC_TEST_VERBOSE=1`, the results are printed per group and per file.
A failing file does not stop the remaining ones.

## Overview

Currently, there are 291 tests, partitioned into the following components. The
`networks` group is not run by default. Without MibS or a second Julia thread,
the tests that need them are skipped with a warning and counted as *broken*.

| Test | Tested features | Tests |
|---|---|---|
| **`core`** (`test/core/`) | | **87** |
| `core/labeling` | Labeling and path enumeration of the A* subsolver | 10 |
| `core/status` | Table of all solver status labels and their MathOptInterface status | 51 |
| `core/gbc` | GBC: optimality and feasibility cuts, two followers, instance input and output | 12 |
| `core/blclag` | BlC with automatic big-M: bilevel subsolver requirement, bilevel JuMP subsolver | 6 |
| `core/numerics` | Numerical safeguards of the cut generation (GBC and BlC) | 8 |
| **`parallel`** (`test/parallel/`) | | **2** |
| `parallel/gbc` | GBC with two follower workers separating concurrently (needs 2 threads) | 2 |
| **`addon`** (`test/addon/`) | | **26** |
| `addon/mibs` | MibS directly and through the Interface, general and integer linking, coupling constraints (needs MibS) | 17 |
| `addon/strong_duality` | StrongDuality on the simple and the facility example | 9 |
| **`interface`** (`test/interface/`) | | **164** |
| `interface/modeling` | Model creation with the Interface macros | 21 |
| `interface/compatibility` | Table of all compatibility rules; models without followers | 58 |
| `interface/coupling` | `@coupling`; coupling constraints with BlC, StrongDuality, and GBC | 13 |
| `interface/mapping` | Mapping from the Interface to the Core and AddOn solvers | 25 |
| `interface/custom_subsolver` | Custom subsolvers with GBC and BlC; status and message of subsolver errors | 12 |
| `interface/io` | Reading and writing BOBILib files, including linking and coupling rows | 35 |
| **`benchmark`** (`test/benchmark/`) | | **12** |
| `benchmark/experiments` | `run_experiments` with models and solvers, summary rows | 12 |
| **`networks`** (`examples/HNDP/`, not run by default) | | **114** |
| `networks/generator` | Generator functions | 39 |
| `networks/arc_model` | Arc-based formulations | 29 |
| `networks/path_model` | Path-based formulations | 46 |
