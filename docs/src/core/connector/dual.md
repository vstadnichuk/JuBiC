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

With `pareto`, a Pareto step follows step 3, see below.

## Pareto-Optimal Cuts

``(D)`` usually has many optimal points. Following
[Magnanti and Wong (1981)](https://doi.org/10.1287/opre.29.3.464), the Pareto
step selects the one whose optimality cut has the largest value at a reference
point. For a reference point ``x^\circ`` with follower cost ``c^\circ``, the
cut of the point ``(s, k, g)`` has the value

```math
(1 - G)(s - \bar c g) + G L - \sum_{a \in A} u_a x^\circ_a k_a - (c^\circ - \bar c) g,
\qquad G = \sum_{a:\, \bar y_a = 1} (1 - x^\circ_a),
```

where ``u_a`` is the capacity of resource ``a``, ``L`` the lower bound on the
follower's contribution (`lower_bound_obj_contribution`), and ``G`` the value
of the cut's bound term ``\xi \sum_{a: \bar y_a = 1}(1 - x_a)``,
``\xi = s - \bar c g - L``, at ``x^\circ``. Up to the constant ``G L``, the
Pareto step therefore solves

```math
\max\Big\{ \sigma s - \sum_{a \in A} w_a k_a - w_g g \;:\; (s, k, g) \text{ feasible for } (D),\;
  s - \sum_{a \in A} \hat x_a k_a - \bar c\, g \ge z^* - \varepsilon \Big\}
```

with the weights ``\sigma = 1 - G``, ``w_a = u_a x^\circ_a``,
``w_g = c^\circ - G \bar c``, where ``z^*`` is the optimal value of ``(D)`` and
``\varepsilon`` is `pareto_band_tolerance`. It uses the same pricing as steps
2–3. The `pareto` settings differ only in the weights.

**Heuristic weights (`PARETO_OPTIMALITY_ONLY`).**
``\sigma = 1``, ``w_a = 1 + \hat x_a``, ``w_g = \bar c + M`` with

```math
M = \max\{r_{\bar p} - L, 0\} + 0.1 ,
```

rounded up with `integer_obj`. This is the reference point
``u_a x^\circ_a = 1 + \hat x_a``, ``c^\circ = \bar c + M`` without the bound
term (``G = 0``); it lies outside ``[0, 1]``. On the optimal face, the
objective equals ``z^* - \sum_a k_a - M g``, so the step minimizes
``\sum_a k_a + M g``: small coefficients, and a small ``g`` first because ``M``
exceeds the range of the follower's contribution. With Gurobi, this objective
is the second objective of a hierarchical objective, optimized in the same
solves as steps 2–3.

**Core point weights (`PARETO_CORE_POINT`).** ``x^\circ`` is the core point of
Papadakos (2008): it starts at 0.5 and moves halfway to every master solution
that GBC accepts, and ``c^\circ = \bar c``. This gives ``\sigma = 1 - G``,
``w_a = u_a x^\circ_a``, ``w_g = (1 - G) \bar c``. The bounds ``k_a \le B``
(``B`` at least the current ``k_a`` and ``M``) keep the restricted LP bounded.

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
