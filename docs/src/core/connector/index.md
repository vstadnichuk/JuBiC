# Connector LP

JuBiC has several solvers for the connector LP of [GBC](../gbc.md), chosen
with the parameter `connector` (Interface: `GBC(connector = ...)`):

| `connector` | Page | Method | Needs an LP solver |
|---|---|---|---|
| `:dual` (default) | [Dual connector](dual.md) | the connector LP itself, row generation | yes |
| `:primal` | [Primal connector](primal.md) | its Dantzig-Wolfe primal, column generation | yes |
| `:combinatorial` | [Combinatorial connector](combinatorial.md) | closed-form master and greedy cover | no |

## Problem Setting

Let ``P`` be the follower's solutions with all resources available. A solution
``p \in P`` has follower cost ``c_p``, leader contribution ``r_p``, and
resource set ``A_p``. At a binary master solution ``\bar x``, ``\hat x_a`` is
the capacity of resource ``a`` and ``\bar c`` the follower's optimal value.
Each connector solves

```math
\begin{aligned}
(D)\quad \max\quad & s - \sum_{a \in A} \hat x_a k_a - \bar c\, g \\
\text{s.t.}\quad & s - \sum_{a \in A_p} k_a - c_p\, g \le r_p \qquad p \in P, \\
& k \ge 0,\; g \ge 0 .
\end{aligned}
```

GBC builds the optimality cut from an optimal point ``(s, k, g)``, and the
feasibility cut from an unbounded ray if ``\bar x`` admits no follower
solution (see [GBC](../gbc.md#Connector-LP)).

## Pricing

``P`` is not enumerated. A connector keeps a pool of follower solutions and
adds violated ones from the subsolver's `separation!`, which solves the
follower problem with an objective given by the current point. See
[Subsolvers](../subsolvers.md) for its interface. With `warmstart = true`, the
pool is kept for later master solutions.

## Pareto-Optimal Cuts

``(D)`` usually has many optimal points, which give cuts of different
strength at other master solutions. With `pareto`, the connector selects the
optimal point whose optimality cut has the largest value at a reference point
(Magnanti–Wong). The [dual connector](dual.md#Pareto-Optimal-Cuts) page
defines this step; the [primal connector](primal.md) solves its LP dual. The
settings differ only in the reference point:

| `pareto` | Reference point |
|---|---|
| `PARETO_NONE` | none: the first optimal point |
| `PARETO_OPTIMALITY_ONLY` | a fixed heuristic point, which prefers small coefficients |
| `PARETO_CORE_POINT` | the core point of Papadakos (2008) |

The combinatorial connector uses its minimal cover for both Pareto settings.
Feasibility cuts are not refined; the legacy setting
`PARETO_OPTIMALITY_AND_FEASIBILITY` acts as `PARETO_OPTIMALITY_ONLY` and gives
a warning.

## Abstract Connector LP

A connector is a subtype of `AbstractConnectorLP{T}`
(`src/model_structs/connector_lp.jl`). Its fields are

- `lp`: the LP model (empty for the combinatorial connector);
- `A`, `link_vars`: the resources and their linking variables in the master;
- `sub_solver`: the follower subsolver used for pricing;
- `lower_bound_obj_contribution`: a lower bound ``L`` on the follower's
  contribution, used in the cut;
- `blc_cut_generator`: the BlC subroutine for `big_m_with_lc`, or `nothing`;
- `my_subsolutions`: the pool;
- `g_round_digits`, `numeric_state`: numerical settings and the state of the
  current solve, including the point `numeric_state[:point]` (keys `:s`, `:g`,
  `:k`).

`genBenders_cut!` computes one cut with the functions a connector type
implements:

| Function | Purpose |
|---|---|
| `_prepare_optimality!`, `_prepare_feasibility!` | set up the solve for an optimality or a feasibility cut |
| `iterate_subsolver` | compute the point, pricing with `separation!` |
| `_needs_pareto_phase`, `_pareto_phase!` | Pareto step after `iterate_subsolver`, if the connector has one |
| `_check_feasibility_certificate` | check the point of a feasibility cut |
| `_add_subsolution!`, `_clear_pool!` | add a follower solution to the pool, empty the pool |
| `_store_point!` | store the point in `numeric_state[:point]` |
| `_finish_connector_solve!` | clean up after the cut |

`build_opt_cut` and `build_feas_cut` read only `numeric_state[:point]` and are
shared by all connectors.

## Parameters

| Parameter | Effect |
|---|---|
| `connector` | `:dual`, `:primal`, or `:combinatorial` |
| `combinatorial_cover` | `:incremental` (default) or `:rebuild` cover between rounds (combinatorial connector) |
| `pareto` | Pareto-optimal cuts, see above |
| `pareto_band_tolerance` | allowed loss of the connector objective in the Pareto step (LP connectors) |
| `warmstart` | keep the pool between master solutions |
| `infinity` | bound for feasibility cuts of subsolvers without leader weight 0 (LP connectors) |
| `connector_s_bound` | permanent upper bound on ``s`` (dual connector) |
