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
| `pareto` | `PARETO_OPTIMALITY_ONLY` | Reference point of the [Pareto-optimal cuts](../core/connector/index.md#Pareto-Optimal-Cuts): `PARETO_NONE` (no Pareto step), `PARETO_OPTIMALITY_ONLY` (heuristic point, small coefficients; GBC, and BlC with automatic big-M) or `PARETO_CORE_POINT` (core point; GBC with `connector = :dual` or `:primal`, otherwise as `PARETO_OPTIMALITY_ONLY`). The legacy setting `PARETO_OPTIMALITY_AND_FEASIBILITY` acts as `PARETO_OPTIMALITY_ONLY` and gives a warning |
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
| `connector` | `:dual` | GBC | How the cut-generating connector LP is solved: `:dual` (row generation), `:primal` (column generation, cuts from the duals), or `:combinatorial` (closed form and greedy cover, no LP solver); see [Connector LP](../core/connector/index.md) |
| `combinatorial_cover` | `:incremental` | GBC | With `connector = :combinatorial`: `:incremental` keeps the cover between rounds while `s` and `g` are unchanged, `:rebuild` recomputes the greedy cover in every round; see [Combinatorial connector](../core/connector/combinatorial.md) |
| `infinity` | `1e9` | GBC, BlC | Value treated as infinity in the cut-generating LPs; GBC uses it only for feasibility cuts of followers whose subsolver cannot price with leader weight 0 |
| `connector_s_bound` | `nothing` | GBC | Explicit bound on the constant `s` of the dual cut-generating LP (`nothing`: no bound) |
| `g_round_digit` | `0` | GBC | Rounding of the cut-generating LP |
| `pareto_band_tolerance` | `1e-4` | GBC | Tolerance of the Pareto-optimal cuts |
| `blc_pareto_band_tolerance` | `1e-4` | GBC, BlC | Tolerance of the Pareto-optimal Benders-like coefficients |

## StrongDuality

| Parameter | Default | Description |
|---|---|---|
| `product` | `:indicator` | Linearization of the products of leader variables and duals: `:indicator` (Gurobi [indicator constraints](https://docs.gurobi.com/projects/optimizer/en/current/concepts/modeling/constraints.html#simple-constraints)) or `:big_m` (needs [big-M values](big_m.md)) |
| `threads` | `8` | Threads of the MIP solver |

## BVH

| Parameter | Default | Description |
|---|---|---|
| `threads_master`, `threads_sub`, `parallel_separation`, `parallel_subsolvers` | see [Parallelization](parallelization.md) | Threads and workers |
| `partial_decomposition` | `true` | Add the follower constraints to the master problem |
| `pareto` | `:none` | [Pareto selection](../addon/bvh.md#Pareto-Cuts) of the cuts: `:none`, `:core_point` or `:coefficients` |

The form of the cuts follows from the model: followers with [big-M values](big_m.md) use the classical form, the others the no-good form.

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
