# Combinatorial Connector (`:combinatorial`)

The combinatorial connector computes an optimal point of the
[connector LP](index.md) in closed form and with a greedy cover, so it needs no
LP solver, for example if none is available.

## Problem Setting

We assume binary linking variables: ``\hat x_a = 1`` for the open resources
and ``\hat x_a = 0`` for the closed resources ``B = \{a : \bar x_a = 0\}``.
With the follower's optimal value ``\bar c`` at ``\bar x``, let

```math
\theta = \min\{ r_p : p \in P,\ A_p \cap B = \emptyset,\ c_p = \bar c \}
```

be the smallest leader contribution of an optimal follower solution at
``\bar x``. A point ``(s, k, g)`` with ``g \ge 0`` and

```math
s = \theta + \bar c\, g, \qquad k_a = 0 \quad a \notin B,
```

is optimal for ``(D)`` if ``k \ge 0`` satisfies the covering constraints

```math
\sum_{a \in A_p \cap B} k_a \;\ge\; d_p := s - r_p - g\, c_p \qquad p \in P .
```

*Proof sketch.* The covering constraints are the rows of ``(D)``, so the point
is feasible. Its objective is ``s - \bar c\, g = \theta``, since ``k_a = 0`` on
open resources and ``\hat x_a = 0`` on closed ones. The follower solution
attaining ``\theta`` is a feasible solution of the LP dual of ``(D)`` with the
same value, so both are optimal.

## Optimality Cuts

Each round has a master step on the pool ``P'`` and one pricing call:

**A. Master in closed form.** Let

```math
F = \{p \in P' : A_p \cap B = \emptyset\}, \qquad
F^* = \{p \in F : c_p = \bar c\} \subseteq F
```

be the pool solutions that use only open resources, and among them the optimal
follower solutions (``\bar p \in F^*``). Then

```math
\theta = \min_{p \in F^*} r_p, \qquad
g = \max\Big\{ 0,\ \max_{p \in F \setminus F^*} \frac{\theta - r_p}{c_p - \bar c} \Big\}, \qquad
s = \theta + \bar c\, g .
```

**B. Greedy cover.** For each ``p \in P' \setminus F``, the residual is
``\rho_p = d_p - \sum_{a \in A_p \cap B} k_a`` (the solutions in ``F`` already
have ``d_p \le 0``). Starting from ``k = 0``, the greedy repeatedly raises the
closed resource that lies in the most rows with ``\rho_p > 0``, by the smallest
of these residuals, until all ``\rho_p \le 0``. By default
(`combinatorial_cover = :incremental`), step B keeps ``k`` from the previous
round if ``s`` and ``g`` did not change, so only the new rows need to be
covered.

**C. Pricing.** Call `separation!` with ``(s, k, g)`` and leader weight 1. If
it returns a violated ``y``, add ``y`` to the pool and go to step A. Otherwise
``(s, k, g)`` is optimal.

**Pareto-optimal cuts.** With `pareto`, each step B is followed by a
minimality pass, which lowers each ``k_a`` in reverse pick order by the
smallest slack ``\sum_{b \in A_p \cap B} k_b - d_p`` of its rows. Afterwards no
``k_a`` can be lowered without uncovering a pool row. A ``k`` that is
componentwise minimal on the pool and covers all of ``P`` is componentwise
minimal for ``P``.

## Feasibility Cuts

GBC fixes ``s = 1``, ``g = 0`` and runs steps B and C with leader weight 0.
Every follower solution then needs ``\sum_{a \in A_p \cap B} k_a \ge 1``,
which makes ``(1, k, 0)`` a ray of ``(D)``. The cut has 0/1 coefficients.

With these unit rows, step B is the greedy set-cover heuristic of
[Chvátal (1979)](https://doi.org/10.1287/moor.4.3.233), so we expect its
approximation factor ``H(\Delta) \le 1 + \ln \Delta`` on the pool, where
``\Delta`` is the largest number of rows containing one resource.

**Legacy.** If `supports_zero_leader_weight(sub)` is `false`, GBC uses
``k_a = 1`` for all ``a \in B``: every follower solution uses a closed
resource, so the cut ``\sum_{a \in B} x_a \ge 1`` is valid without pricing.

## Parameters

| Parameter | Effect |
|---|---|
| `combinatorial_cover = :incremental` (default) | step B keeps ``k`` from the previous round, as described above |
| `combinatorial_cover = :rebuild` | step B always restarts from ``k = 0`` |
