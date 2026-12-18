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

**Pareto-optimal cuts.** The primal connector solves the LP dual of the
[Pareto step of the dual connector](dual.md#Pareto-Optimal-Cuts) with weights
``\sigma``, ``w_a``, ``w_g``, in the form of Papadakos (2008). The dual
variables ``\mu`` of the band constraint and ``\beta_a`` of the bounds
``k_a \le B`` become new columns, and the weights become right-hand sides:

```math
\begin{aligned}
(P_M)\quad \min\quad & \sum_{p \in P'} r_p f_p - (z^* - \varepsilon)\, \mu + B \sum_{a \in A} \beta_a \\
\text{s.t.}\quad & \sum_{p \in P'} f_p - \mu = \sigma && [s] \\
& \sum_{p \in P' :\, a \in A_p} f_p - \hat x_a \mu - \beta_a \le w_a \quad a \in A && [k_a] \\
& \sum_{p \in P'} c_p f_p - \bar c\, \mu \le w_g && [g] \\
& f \ge 0,\; \mu \ge 0,\; \beta \ge 0 .
\end{aligned}
```

The columns ``\beta`` are used only for `PARETO_CORE_POINT`. For example, with
the core point weights the right-hand sides are ``1 - G``, ``u_a x^\circ_a``
and ``(1 - G)\bar c``. ``(P_M)`` uses the same columns ``f`` as ``(P)``.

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
