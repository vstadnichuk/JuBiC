# Benders Subproblem Decomposition (`BVH`)

`BVH` is the Benders subproblem decomposition of Byeon and Van Hentenryck,
[*Benders Subproblem Decomposition for Bilevel Problems with Convex Follower*](https://arxiv.org/abs/1902.04375)
(INFORMS Journal on Computing, 2022), for followers that are linear programs.
This page describes the algorithm and its Core objects; the
[Interface](../interface/solvers.md#BVH) page shows how to call it on a
`JuBiCModel`.

## Mathematical Structure

Follower ``k`` solves the LP

```math
O_k(x) = \min\{ c_k(y_k) : A_k y_k \le b_k(x) \},
```

where the right-hand sides ``b_k(x) = b^0_k - B_k x`` of the linking
constraints depend on the binary leader variables ``x``. The master contains
one variable ``t`` per BVH subsolver that estimates the followers' contribution
to the leader objective.

**Response problem.** For a leader decision ``\hat x``, BVH computes ``O_k(\hat x)``
for every follower and then solves

```math
\begin{aligned}
D(\hat x) = \min\quad & \sum_k r_k(y_k) \\
\text{s.t.}\quad & A_k y_k \le b_k(\hat x) && [\pi_k] \\
& c_k(y_k) \le O_k(\hat x) && [w_k \ge 0]
\end{aligned}
```

with the coupling constraints of the followers. ``D(\hat x)`` is the
contribution of the followers at ``\hat x``. The duals ``(\pi, w)`` give a cut on
``t``; any dual-feasible solution gives a valid cut, an optimal one makes it
exact at ``\hat x``. BVH adds the cuts in a lazy constraint callback, and a
feasibility cut if some follower has no solution at ``\hat x``. If the
separation of a candidate does not finish within the time limit, BVH stops as
GBC does (see [Numerics and Status](numerics_and_status.md)): it reports the best
master solution whose subproblems were all separated.

**No-good form.** The value rows depend on ``x`` through ``O_k(x)``, which is
not known in closed form. With an upper bound ``M_k \ge O_k(x)``, the cut

```math
t \ge D(\hat x) + \sum_k \pi_k^\top \big(b_k(x) - b_k(\hat x)\big)
      - \sum_k w_k \,(M_k - O_k(\hat x))\, g_k(x)
```

is valid for all leader decisions, where
``g_k(x) = \sum_{v \in N_k:\, \hat x_v = 1} (1 - x_v) + \sum_{v \in N_k:\, \hat x_v = 0} x_v``
is the no-good term over the leader variables ``N_k`` of follower ``k``'s
linking constraints. ``M_k`` is computed from the follower LP unless the
user gives it.

**Classical form (dual bounds).** If follower ``k`` has bounds
``|\lambda_{ka}| \le M_{ka}`` on the duals of its linking constraints, the
master contains its LP dual instead: dual variables ``\lambda_k`` with dual
feasibility ``A_k^\top \lambda_k = c_k`` and the dual objective
``V_k(x) = \lambda_k^\top b_k(x)``. The products ``\lambda_{ka} x_v`` are
linearized by McCormick inequalities, which are exact for binary ``x``. The cut
uses ``V_k(x)`` instead of the no-good term:

```math
t \ge D(\hat x) + \sum_k \pi_k^\top \big(b_k(x) - b_k(\hat x)\big)
      - \sum_k w_k \,\big(V_k(x) - O_k(\hat x)\big).
```

By weak duality, ``V_k(x) \le O_k(x)``; the master can choose ``\lambda_k`` with
``V_k(x) = O_k(x)`` if the bounds admit an optimal dual solution. Then the cut
is valid and does not depend on ``M_k``. The master has the size of the strong
duality reformulation with big-M products (`StrongDuality(product = :big_m)`).
Followers with and without dual bounds can be mixed.

**Coupled followers.** Followers that share coupling constraints are merged
into one BVH subsolver with one response problem and one ``t``.

**Partial decomposition.** With `partial_decomposition = true`, the master
also contains the follower constraints, the linking and coupling constraints,
and ``t \ge \sum_k r_k(y_k)`` (the initial master of the paper). Without it,
BVH needs a finite lower bound on ``t``, which it computes from the follower
LPs.

## Pareto Cuts

The response problem often has several optimal dual solutions. With
`pareto != :none`, BVH solves one more LP per optimality cut that selects one
of them, in the form of Papadakos (2008): among the dual solutions with value
at least ``D(\hat x) - \varepsilon``, it maximizes ``q^\top \pi`` for a vector
``q`` of right-hand sides.

| `pareto` | Selection |
|---|---|
| `:none` | the first optimal dual solution |
| `:core_point` | the largest cut value at a core point ``x^\circ`` (Magnanti–Wong); ``x^\circ`` starts at 0.5 and moves halfway to every bilevel-feasible ``\hat x`` that needs no cut |
| `:coefficients` | the smallest weighted sum of the cut coefficients ``\sum_i \lvert\pi_i\rvert \lVert a_i \rVert_1 + \sum_k w_k (M_k - O_k)\lvert N_k \rvert`` (classical form: ``w_k (\lvert O_k - c_k^0 \rvert + 1)``) |

If the Pareto LP fails, the cut without Pareto selection is used.

## JuBiC Object Structure

`solve_instance!(inst, params::BVHparam)` expects

- `inst.master isa BVHMaster`: the leader model, the variables ``t`` by
  subsolver name, and the leader variables of the linking rows;
- `inst.subproblems`: one `SubSolverBVH` per group of coupled followers. Each
  holds the follower LPs (`BVHMember`), the response model and the rows whose
  right-hand side depends on ``x``. A member with dual bounds also holds
  ``V_k(x)`` as an expression in master variables.

The Interface builds these objects from a `JuBiCModel` (including the dual
blocks in the master); building them by hand is not supported.

`BVHparam` holds the solver wrapper, output settings, `runtime`, `seed`, the
thread limits `threads_master` and `threads_sub_con`, `parallel_separation`,
`parallel_subsolvers`, `partial_decomposition` and `pareto`.

## Statistics

| Statistic | Meaning |
|---|---|
| `BVHOptCuts`, `BVHFeasCuts` | number of optimality and feasibility cuts |
| `BVHSeparations`, `SepaTime` | number of separations and their time |
| `BVHFollowers` | the BVH subsolvers (merged followers joined by `+`) |
| `BVHDualBoundFollowers` | the followers that use the classical form |
| `BVHPareto`, `BVHParetoCuts`, `BVHParetoFailures`, `BVHParetoTime` | Pareto setting, cuts with and without a successful Pareto LP, and its time |
| `BVHStatus`, `UnverifiedIncumbent` | `Timeout_Submodel` or `Terminate` if the run was interrupted; 1 if the master's incumbent was replaced by a separated solution |
