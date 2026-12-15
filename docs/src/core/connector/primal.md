# Primal Connector (`:primal`)

The primal connector solves the Dantzig-Wolfe reformulation of the
[connector LP](index.md) by column generation and reads the cut coefficients
from its duals.

## Formulation

The LP dual of ``(D)`` on the pool ``P' \subseteq P``, with one variable
``f_p`` per follower solution, is

```math
\begin{aligned}
(P)\quad \min\quad & \sum_{p \in P'} r_p f_p \\
\text{s.t.}\quad & \sum_{p \in P'} f_p = 1 && [s] \\
& \sum_{p \in P' :\, a \in A_p} f_p \le \hat x_a \quad a \in A && [k_a] \\
& \sum_{p \in P'} c_p f_p \le \bar c && [g] \\
& f \ge 0 .
\end{aligned}
```

``f`` is a convex combination of follower solutions that respects the
capacities ``\hat x`` and the follower's optimal value ``\bar c``. The duals of
the three row types are ``s``, ``-k_a`` and ``-g``.

**Pareto-optimal cuts.** Following
[Magnanti and Wong (1981)](https://doi.org/10.1287/opre.29.3.464), a
Pareto-optimal cut is searched among the optimal points of ``(D)``: an
additional constraint keeps the connector objective at its optimal value
``z^*`` of ``(P)``, and a second objective selects one of these points. JuBiC
uses the heuristic objective ``\min \sum_a k_a + M g`` (``M`` as for the
[dual connector](dual.md)):

```math
\min\Big\{ \sum_{a \in A} k_a + M g \;:\; (s, k, g) \text{ feasible for } (D),\;
  s - \sum_{a \in A} \hat x_a k_a - \bar c\, g \ge z^* - \varepsilon \Big\},
```

where ``\varepsilon`` is `pareto_band_tolerance`. Dualizing this LP brings it
back to the space of the variables ``f``; ``\mu`` is the dual variable of the
additional constraint:

```math
\begin{aligned}
(P_M)\quad \min\quad & \sum_{p \in P'} r_p f_p - (z^* - \varepsilon)\, \mu \\
\text{s.t.}\quad & \sum_{p \in P'} f_p - \mu = 0 && [s] \\
& \sum_{p \in P' :\, a \in A_p} f_p - \hat x_a \mu \le 1 \quad a \in A && [k_a] \\
& \sum_{p \in P'} c_p f_p - \bar c\, \mu \le M && [g] \\
& f \ge 0,\; \mu \ge 0 .
\end{aligned}
```

``(P_M)`` uses the same columns as ``(P)``. Only the column ``\mu``, the
right-hand sides and the objective change.

## Optimality Cuts

Let ``\bar p`` be the follower's optimal solution at the current master
solution ``\bar x``.

1. Add the column of ``\bar p`` (``(P)`` is therefore feasible).
2. Solve ``(P)`` and read ``(s, k, g)`` from the duals.
3. Call `separation!` with ``(s, k, g)`` and leader weight 1. A violated ``y``
   has negative reduced cost; add its column and go to step 2.

With `pareto`, GBC then switches to ``(P_M)`` and repeats steps 2–3 on it.
Its duals give the cut.

## Feasibility Cuts

If ``\bar x`` admits no follower solution, GBC drops the cost row (``g = 0``)
and adds an artificial column ``w`` to the convexity row:

```math
\begin{aligned}
\min\quad & w \\
\text{s.t.}\quad & \sum_{p \in P'} f_p + w = 1 && [s] \\
& \sum_{p \in P' :\, a \in A_p} f_p \le \hat x_a \quad a \in A && [k_a] \\
& f \ge 0,\; w \ge 0 .
\end{aligned}
```

``w`` is an auxiliary variable that measures the violation of feasibility, and
the LP searches for the combination with the smallest violation. Pricing uses
leader weight 0. If ``w > 0`` after pricing, the duals satisfy
``\sum_{a \in A_p} k_a \ge s`` for every follower solution ``p`` and
``s - \sum_a \hat x_a k_a = w > 0``, so ``\sum_a (k_a / s)\, x_a \ge 1`` holds
for every leader decision with a feasible follower and cuts off ``\bar x``.

**Legacy.** If `supports_zero_leader_weight(sub)` is `false`, the objective is
``\sum_p r_p f_p + \text{infinity} \cdot w`` (`infinity`, default ``10^9``),
and pricing uses leader weight 1. ``w`` is then a penalized slack, and its dual
bound becomes ``s \le`` `infinity`, as for the bounded variant of the
[dual connector](dual.md).

Feasibility cuts are not Pareto-refined.
