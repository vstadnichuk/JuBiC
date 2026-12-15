# Dual Connector (`:dual`)

The default connector solves the [connector LP](index.md) ``(D)`` in the cut
coefficients directly, by row generation.

## Formulation

```math
\begin{aligned}
\max\quad & s - \sum_{a \in A} \hat x_a k_a - \bar c\, g \\
\text{s.t.}\quad & s - \sum_{a \in A_p} k_a - c_p\, g \le r_p \qquad p \in P' \subseteq P, \\
& k \ge 0,\; g \ge 0 ,
\end{aligned}
```

where ``P'`` is the pool. ``s`` and ``g`` have no bounds.

## Optimality Cuts

Let ``\bar p`` be the follower's optimal solution at the current master
solution ``\bar x``.

1. Add the row of ``\bar p`` (the LP is therefore bounded).
2. Solve the LP and read ``(s, k, g)``.
3. Call `separation!` with ``(s, k, g)`` and leader weight 1. If it returns a
   violated ``y``, add its row and go to step 2.

**Pareto-optimal cuts.** With `pareto` and Gurobi, the LP gets a hierarchical
objective: first the connector objective, then

```math
\min\; \sum_{a \in A} k_a + M g, \qquad M = \max\{r_{\bar p} - L, 0\} + 0.1 ,
```

where ``L`` is the lower bound on the follower's contribution
(`lower_bound_obj_contribution`). ``M`` exceeds the range ``r_{\bar p} - L`` of
the follower's contribution, so a smaller ``g`` is preferred over smaller
``k_a``. The first objective may lose `pareto_band_tolerance`. With
`integer_obj`, ``M`` is rounded up. Both objectives are optimized in the same
solves of steps 2–3. With other LP solvers, after step 3 a second LP minimizes
``\sum_a k_a + M g`` subject to the connector objective staying within
`pareto_band_tolerance` of its optimum, again with pricing.

## Feasibility Cuts

If ``\bar x`` admits no follower solution, GBC fixes ``g = 0``, removes the
bound on ``s``, and prices the homogeneous rows

```math
s - \sum_{a \in A_p} k_a \le 0 \qquad p \in P' .
```

1. Solve the LP. It is unbounded; read the ray ``(s, k)`` of Gurobi's
   unboundedness certificate and scale it to ``s = 1``.
2. Call `separation!` with ``(1, k, 0)`` and leader weight 0. It returns a
   follower solution ``y`` minimizing ``\sum_{a \in A} k_a y_a``. If
   ``\sum_{a \in A_y} k_a < 1``, the row of ``y`` is violated; add it and go
   to step 1.

Otherwise ``\sum_{a \in A_p} k_a \ge 1`` holds for all ``p \in P``, while
``\sum_a \hat x_a k_a < 1`` (the objective increases along the ray). This gives
the feasibility cut ``\sum_a k_a x_a \ge 1``.

**Legacy.** If `supports_zero_leader_weight(sub)` is `false`, GBC instead
bounds ``s \le`` `infinity` (default ``10^9``), keeps the rows
``s - \sum_{a \in A_p} k_a \le r_p``, and prices with leader weight 1 as for
optimality cuts. The LP is then bounded and the cut uses ``k / s``.

Feasibility cuts are not Pareto-refined.

Gurobi settings: `DualReductions = 0` and `InfUnbdInfo = 1`, so that an
unbounded LP reports a ray.
