# Parameters

Parameters are keyword arguments of the solver objects:

```julia
optimize!(model, GBC(time_limit = 60.0, threads_master = 4, integer_objective = true))
```

## Common parameters

| Parameter | Default | Description |
|---|---|---|
| `time_limit` | `3600.0` | Time limit in seconds |
| `mip` | `GurobiSolver()` | MIP/LP solver used for all MIPs and LPs |
| `seed` | `42` | Random seed of the MIP solver |
| `output` | `OutputOptions()` | Output files and logs, see below |

`MibS` only has these parameters (its `mip` is used while building the MibS
input).

## GBC and BlC

| Parameter | Default | Description |
|---|---|---|
| `threads_master`, `threads_sub`, `parallel_separation`, `parallel_subsolvers` | see [Parallelization](parallelization.md) | Threads and workers |
| `integer_objective` | `false` | The objective values are integral; JuBiC rounds numerically integral values in the cut generation |
| `pareto` | `PARETO_OPTIMALITY_ONLY` | Pareto-optimal cuts: `PARETO_NONE`, `PARETO_OPTIMALITY_ONLY`, or `PARETO_OPTIMALITY_AND_FEASIBILITY` (GBC, and BlC with automatic big-M) |
| `warmstart` | `true` | Keep the cut-generating LPs between iterations (GBC, and BlC with automatic big-M) |

**GBC only**

| Parameter | Default | Description |
|---|---|---|
| `partial_decomposition` | `true` | Add the LP relaxation of each follower to the master problem |
| `big_m_with_lc` | `false` | Strengthen the cuts with Benders-like coefficients (needs bilevel subsolvers) |
| `trim_coeff` | `true` | Bound the cut coefficients |

**BlC only**

| Parameter | Default | Description |
|---|---|---|
| `big_m` | `:auto_if_missing` | `:user` (the model's [big-M values](big_m.md)), `:auto` (automatic generation), or `:auto_if_missing` (the model's big-M values if set for all followers, otherwise automatic generation) |
| `follower` | `:auto` | Bilevel subsolver for automatic big-M: `:auto` (custom, set with `set_bilevel_subsolver`), `:jump`, or `:mibs` |

**Numerical settings**

| Parameter | Default | Solver | Description |
|---|---|---|---|
| `infinity` | `1e9` | GBC, BlC | Value treated as infinity in the cut-generating LPs |
| `connector_s_bound` | `nothing` | GBC | Explicit bound on the constant of the cut-generating LP (`nothing`: `infinity`) |
| `g_round_digit` | `0` | GBC | Rounding of the cut-generating LP |
| `pareto_band_tolerance` | `1e-4` | GBC | Tolerance of the Pareto-optimal cuts |
| `blc_pareto_band_tolerance` | `1e-4` | GBC, BlC | Tolerance of the Pareto-optimal Benders-like coefficients |

## StrongDuality

| Parameter | Default | Description |
|---|---|---|
| `product` | `:indicator` | Linearization of the products of leader variables and duals: `:indicator` (Gurobi [indicator constraints](https://docs.gurobi.com/projects/optimizer/en/current/concepts/modeling/constraints.html#simple-constraints)) or `:big_m` (needs [big-M values](big_m.md)) |
| `threads` | `8` | Threads of the MIP solver |

## Output

`OutputOptions` controls the files a solver writes:

| Parameter | Default | Description |
|---|---|---|
| `folder` | `nothing` | Output folder; `nothing` uses a new temporary folder per solve |
| `format` | `"lp"` | File format of written models |
| `write_logs` | `false` | Write models, solutions and solver logs |
| `debug` | `false` | Write additional debug output |

```julia
optimize!(model, GBC(output = OutputOptions(folder = "run1", write_logs = true)))
```
