# Benders Subproblem Decomposition (`BVH`)

`BVH` implements the decomposition approach of Byeon and Van Hentenryck,
[*Benders Subproblem Decomposition for Bilevel Problems with Convex Follower*](https://arxiv.org/abs/1902.04375)
(INFORMS Journal on Computing, 2022), in the variant for followers that are
linear programs.

## Mathematical Structure

JuBiC considers the optimistic bilevel problem

```math
\begin{aligned}
\min_{x,\,y}\quad & d^\top x + \sum_{k \in K} r_k^\top y_k \\
\text{s.t.}\quad & x \in X \subseteq \{0,1\}^n, \\
& y_k \in \arg\min_{y} \big\{ c_k^\top y : A_k y \le b_k(x) \big\}, && k \in K,
\end{aligned}
```

with ``b_k(x) = b_k - B_k x``. The rows of ``A_k y \le b_k(x)`` with
``B_k \ne 0`` are the linking constraints of follower ``k``. The optimal value
of follower ``k`` is

```math
O_k(x) = \min_{y} \big\{ c_k^\top y : A_k y \le b_k(x) \big\}.
```

The master is

```math
\min_{x,\,t}\ \Big\{ d^\top x + \sum_{k \in K} t_k : x \in X,\ t_k \ge L_k,\ \text{cuts} \Big\},
```

where ``t_k`` estimates the contribution ``r_k^\top y_k`` of follower ``k``
and ``L_k`` is a lower bound on it, computed from the follower LP. BVH adds the
cuts in a lazy constraint callback.

**Separation.** For a master solution ``\hat x``, BVH computes ``O_k(\hat x)``
and solves the response problem

```math
\begin{aligned}
D_k(\hat x) = \min_{y}\quad & r_k^\top y \\
\text{s.t.}\quad & A_k y \le b_k(\hat x) && [\pi_k \le 0] \\
& c_k^\top y \le O_k(\hat x) && [w_k \ge 0].
\end{aligned}
```

``D_k(\hat x)`` is the follower's contribution at ``\hat x``. An optimal dual
solution ``(\pi_k, w_k)`` gives the optimality cut

```math
t_k \ge D_k(\hat x) + \pi_k^\top \big(b_k(x) - b_k(\hat x)\big) - w_k \big(O_k(x) - O_k(\hat x)\big).
```

If follower ``k`` has no solution at ``\hat x``, a Farkas ray ``\pi_k`` of its
LP gives the feasibility cut ``\pi_k^\top b_k(x) \le 0``.

**Classical cuts (with big-M values).** If the linking constraints have the
interdiction form ``y_a \le x_a``, ``O_k(x)`` can be expressed by the classical
strong duality reformulation ``V_k(x) = \lambda_k^\top b_k(x)`` with
``A_k^\top \lambda_k = c_k``. In this case, the user can provide custom big-M
values ``M_{ka}``, which bound the duals ``\lambda_{ka}`` in the McCormick
linearization of the products ``\lambda_{ka} x_a``. This results in the cut

```math
t_k \ge D_k(\hat x) + \pi_k^\top \big(b_k(x) - b_k(\hat x)\big) - w_k \big(V_k(x) - O_k(\hat x)\big).
```

**No-good cuts (without big-M values).** If no big-M values are provided, BVH
falls back to the no-good cuts, which replace ``O_k(x)`` by the bound

```math
O_k(x) \le O_k(\hat x) + \big(M_k - O_k(\hat x)\big)\, g_k(x),
\qquad g_k(x) = \sum_{v \in N_k:\, \hat x_v = 1} (1 - x_v) + \sum_{v \in N_k:\, \hat x_v = 0} x_v ,
```

where ``N_k`` are the leader variables of the linking constraints of follower
``k``. The upper bound ``M_k \ge \max_x O_k(x)`` is computed automatically; if
a custom bound is available, it can be set with `set_follower_bound`.

**Coupling constraints.** Coupling constraints are supported. If multiple
followers share a coupling constraint, they are aggregated into a single
follower in the decomposition.

**Partial decomposition.** With `partial_decomposition = true`, the master
also includes the follower constraints, the linking and coupling constraints,
and ``t_k \ge r_k^\top y_k``.

## Pareto Cuts

BVH has a generic implementation of the Pareto-optimal cuts of
[Magnanti and Wong (1981)](https://doi.org/10.1287/opre.29.3.464).

| `pareto` | Selection |
|---|---|
| `:none` | no selection: the first optimal dual solution |
| `:core_point` | the largest cut value at the core point of [Papadakos (2008)](https://doi.org/10.1016/j.orl.2008.01.005) |
| `:coefficients` | the smallest weighted sum of the absolute cut coefficients |

If the Pareto LP fails, the cut without Pareto selection is used.

## JuBiC Object Structure

`solve_instance!(inst, params::BVHparam)` expects:

- `inst.master isa BVHMaster`
- `inst.subproblems` to be a collection of `SubSolverBVH`, one per follower
  (or per group of followers that share coupling constraints)

The Interface builds these objects from a `JuBiCModel`; building them by hand
is not supported.

## Solver Parameters

`BVH` is configured with `BVHparam`. The most relevant inputs are:

- `solver`: the solver wrapper used for the master and the follower LPs.
- `runtime`: runtime limit in seconds.
- `partial_decomposition`: whether the master contains the follower constraints.
- `pareto`: Pareto selection of the cuts (`:none`, `:core_point`, `:coefficients`).
- `parallel_separation`: whether the followers are separated in parallel for one master solution.
- `threads_master` and `threads_sub_con`: thread limits for the master and the follower LPs.

## Statistics

| Statistic | Meaning |
|---|---|
| `BVHOptCuts`, `BVHFeasCuts` | number of optimality and feasibility cuts |
| `BVHSeparations`, `SepaTime` | number of separations and their time |
| `BVHFollowers` | the followers (merged followers joined by `+`) |
| `BVHDualBoundFollowers` | the followers with big-M values (classical cuts) |
| `BVHPareto`, `BVHParetoCuts`, `BVHParetoFailures`, `BVHParetoTime` | Pareto setting, cuts with and without a successful Pareto LP, and its time |
| `BVHStatus`, `UnverifiedIncumbent` | `Timeout_Submodel` or `Terminate` if the run was interrupted; 1 if the master's incumbent was replaced by a separated solution |
