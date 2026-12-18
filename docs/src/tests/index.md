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

Currently, there are 323 tests, partitioned into the following components. The
`networks` group is not run by default. Without MibS or a second Julia thread,
the tests that need them are not run; a warning names them before the tests
start. With `JUBIC_TEST_MIBS=0`, the MibS tests are not run; with `1`, they run
without checking MibS first; by default, JuBiC checks once whether MibS works.

| Test | Tested features | Tests |
|---|---|---|
| **`core`** (`test/core/`) | | **99** |
| `core/labeling` | Labeling and path enumeration of the A* subsolver | 10 |
| `core/status` | Table of all solver status labels and their MathOptInterface status | 51 |
| `core/gbc` | GBC: optimality and feasibility cuts, two followers, instance input and output, Pareto core point, connector statistics | 20 |
| `core/blclag` | BlC with automatic big-M: bilevel subsolver requirement, bilevel JuMP subsolver | 6 |
| `core/numerics` | Numerical safeguards of the cut generation (GBC and BlC) | 8 |
| `core/bvh` | BVH cuts: no-good and classical form, Pareto selection | 3 |
| `core/gbc_timeout` | GBC with a time limit on a network design instance with 100 users | 1 |
| **`parallel`** (`test/parallel/`) | | **2** |
| `parallel/gbc` | GBC with two follower workers separating concurrently (needs 2 threads) | 2 |
| **`addon`** (`test/addon/`) | | **31** |
| `addon/mibs` | MibS directly and through the Interface, general and integer linking, coupling constraints (needs MibS) | 20 |
| `addon/strong_duality` | StrongDuality on the simple and the facility example | 9 |
| `addon/bvh_timeout` | BVH with a time limit on a network design instance with 100 users; the reported objective is checked | 2 |
| **`interface`** (`test/interface/`) | | **179** |
| `interface/modeling` | Model creation with the Interface macros | 21 |
| `interface/compatibility` | Table of all compatibility rules; models without followers | 58 |
| `interface/coupling` | `@coupling`; coupling constraints with BlC, StrongDuality, and GBC | 13 |
| `interface/mapping` | Mapping from the Interface to the Core and AddOn solvers | 25 |
| `interface/custom_subsolver` | Custom subsolvers with GBC and BlC; status and message of subsolver errors; subsolver timeout with GBC and BVH | 14 |
| `interface/bvh` | BVH: merging of coupled followers, solving with and without dual bounds, Pareto cuts, custom subsolvers | 2 |
| `interface/io` | Reading and writing BOBILib files, including linking and coupling rows | 35 |
| `interface/bileveljump` | Conversion of a `JuBiCModel` to BilevelJuMP | 11 |
| **`benchmark`** (`test/benchmark/`) | | **12** |
| `benchmark/experiments` | `run_experiments` with models and solvers, summary rows | 12 |
| **`networks`** (`examples/HNDP/`, not run by default) | | **114** |
| `networks/generator` | Generator functions | 39 |
| `networks/arc_model` | Arc-based formulations | 29 |
| `networks/path_model` | Path-based formulations | 46 |
