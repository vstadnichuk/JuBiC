# Solvers

A `JuBiCModel` is solved with `optimize!(model)`, which uses the solver set
with `set_solver` (default: `GBC()`), or with `optimize!(model, solver)`.

Over time, a variety of solvers were integrated into JuBiC: custom solvers
developed within JuBiC as well as connectors to existing solution methods. The
following table summarizes them.

| Solver | Block | Requirements | Details |
|---|---|---|---|
| [`GBC`](#GBC) | Core | — | [Paper](https://optimization-online.org/?p=28877), [Core](../core/gbc.md) |
| [`BlC` (user big-M)](#BlC-with-user-big-M) | Core | big-M values | [Paper](https://optimization-online.org/?p=28877), [Survey](https://doi.org/10.1016/j.ejco.2021.100007), [Core](../core/blc.md) |
| [`BlC` (automatic big-M)](#BlC-with-automatic-big-M) | Core | a bilevel subsolver per follower | [Branch](https://github.com/vstadnichuk/JuBiC/tree/automated-benders-like-cut-generation-and-its-application-to-the-bilevel-network-design-problem), [Core](../core/blc_lag.md) |
| [`MibS`](#MibS) | AddOn | a working MibS binary | [MibS (COIN-OR)](https://github.com/coin-or/MibS), [AddOn](../addon/mibs.md) |
| [`StrongDuality`](#StrongDuality) | AddOn | followers with integral LP relaxations | [Survey](https://doi.org/10.1016/j.ejco.2021.100007) |
| [`BVH`](#BVH) | Core | LP followers | [Paper](https://arxiv.org/abs/1902.04375), [Core](../core/bvh.md) |

Some solvers require additional user input, given in the *Requirements*
column. When you call `optimize!`, JuBiC first checks these requirements. If
they are not met, nothing is solved and `termination_status(model)` returns
`INVALID_MODEL`. The details are in the compatibility report,
`compatibility_report(model)`, and you can also run the check manually with
`check_compatibility(model, solver)`. The requirements of each solver are
described in its section below.

## Running example

All examples on this page solve the facility problem of
[Getting Started](getting_started.md). The function `facility_model()` builds
it and returns the model, the variables and the two followers:

```julia
using JuBiC, JuMP

A  = 1:3
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2

function facility_model()
    model = JuBiCModel()
    @variable(Upper(model), x[A], Bin)
    @constraint(Upper(model), sum(x[a] for a in A) >= 2)
    F1 = Follower(model, "Customer1")
    @variable(F1, y1[A], Bin)
    @constraint(F1, sum(y1[a] for a in A) == 1)
    @objective(F1, Min, sum(c1[a] * y1[a] for a in A))
    @linking(F1, [a in A], y1[a] <= x[a])
    F2 = Follower(model, "Customer2")
    @variable(F2, y2[A], Bin)
    @constraint(F2, sum(y2[a] for a in A) == 1)
    @objective(F2, Min, sum(c2[a] * y2[a] for a in A))
    @linking(F2, [a in A], y2[a] <= x[a])
    @objective(Upper(model), Min,
        sum(d[a] * x[a] for a in A) + sum(r[a] * (y1[a] + y2[a]) for a in A))
    return model, x, y1, y2, F1, F2
end
```

Its optimum opens facilities 2 and 3, with objective value 7.

## GBC

GBC approximates the followers' value functions with generalized Benders cuts
in the space of the linking variables, as described in our
[paper](https://optimization-online.org/?p=28877). It is JuBiC's default solver.

**Requirements**
- Linking constraints in interdiction form ``y \le x`` with binary leader variables. General linking constraints are transformed automatically (see [Linking](linking.md#General-linking-constraints) and [Transformation of Linking Constraints](linking_transformation.md)).
- To use custom subsolvers, give the linking constraints in interdiction form.
- [Coupling constraints](coupling.md) are not supported.

**Example usage**

```julia
model, x, y1, y2, F1, F2 = facility_model()

# default settings
optimize!(model, GBC())

# integral objective values (see the tip below)
optimize!(model, GBC(integer_objective = true))
objective_value(model)    # 7.0

# time limit, threads of the master problem and of the subproblems, no partial decomposition
optimize!(model, GBC(integer_objective = true, time_limit = 60.0,
                     threads_master = 4, threads_sub = 2, partial_decomposition = false))
```

!!! tip "Set `integer_objective = true` if possible"
    If all objective values are integral, as in the running example, set
    `integer_objective = true`. JuBiC then rounds numerically integral values
    in the cut generation, which avoids most numerical trouble.

**Advanced usage**

For some applications, an explicit MIP formulation of the follower's problem
may not be available. In this case, JuBiC also lets you implement a function
that represents the follower's problem, a **single-level subsolver**. This
function must solve a slightly more general version of the follower's problem:
given weights ``\alpha, \beta \ge 0``, costs ``k_a \ge 0`` and a leader
decision ``\hat x``, find an optimal solution of a weighted version of the
follower's problem. For customer ``f`` of the running example, with preference
costs ``c^f``, this problem is

```math
\begin{aligned}
\min_{y}\quad & \alpha \sum_{a \in A} c^f_a y_a + \beta \sum_{a \in A} r_a y_a + \sum_{a \in A} k_a y_a \\
\text{s.t.}\quad & \sum_{a \in A} y_a = 1, \\
& y_a \le \hat x_a \quad a \in A, \\
& y \in \{0,1\}^A.
\end{aligned}
```

The constraints ``y_a \le \hat x_a`` are the linking constraints for the fixed
leader decision ``\hat x``. JuBiC passes ``\hat x`` as the set of *available*
resources (``\hat x_a = 1``). In the cut generation, all resources are
available (``\hat x = 1``); some resources are unavailable only when JuBiC
computes the follower's response to a concrete leader decision, with
``\alpha = 1``, ``\beta = 0`` and ``k = 0``.

A single-level subsolver is a function that receives the question as a
`FollowerQuery` and returns the solution as a `FollowerResponse`. The weights,
costs and available resources are `q.follower_weight`, `q.leader_weight`,
`q.resource_costs[a]` and `q.available[a]`. The response contains the value of
every linking variable ``y_a`` and the values of the follower objective
``c^f(y)`` and of the follower's leader contribution ``r(y)``. For the
customers, it suffices to try every available facility:

```julia
function customer_subsolver(c)          # c: the customer's preference costs
    return function (q::FollowerQuery)
        best, best_value = nothing, Inf
        for a in A
            q.available[a] || continue
            val = q.follower_weight * c[a] + q.leader_weight * r[a] + q.resource_costs[a]
            if val < best_value
                best, best_value = a, val
            end
        end
        isnothing(best) && return infeasible_response()
        return FollowerResponse(used = Dict(a => a == best ? 1.0 : 0.0 for a in A),
                                follower_objective = c[best], leader_objective = r[best])
    end
end

model, x, y1, y2, F1, F2 = facility_model()
set_subsolver(F1, customer_subsolver(c1))
set_subsolver(F2, customer_subsolver(c2))
optimize!(model, GBC(integer_objective = true))
objective_value(model)    # 7.0
```

The full contract of these functions is described in
[Custom subsolvers](custom_subsolvers.md). A larger example is the
[A* routing subsolver](../networks/astar_tutorial.md) of JuBiC Networks. For more
complex applications, for example bilevel subsolvers that strengthen the GBC
cuts (`GBC(big_m_with_lc = true)`), see the [Core documentation](../core/gbc.md).

## BlC with user big-M

BlC approximates the followers' value functions with Benders-like cuts on the
high-point relaxation. The general idea is described in the survey by Kleinert,
Labbé, Ljubić and Schmidt,
[*A Survey on Mixed-Integer Programming Techniques in Bilevel Optimization*](https://doi.org/10.1016/j.ejco.2021.100007)
(2021), and our [paper](https://optimization-online.org/?p=28877) adapts it to
JuBiC's setting. Each cut needs a big-M value per follower and resource, which
you provide.

**Requirements**
- Every follower has a JuMP model.
- Linking constraints in interdiction form ``y \le x`` with binary variables. General linking constraints are not accepted.
- Big-M values for every follower, set with `set_big_m` (see
  [Big-M values](big_m.md)).

**Example usage**

```julia
model, x, y1, y2, F1, F2 = facility_model()
set_big_m(model, (a, follower) -> 10.0)    # a sufficiently large number

optimize!(model, BlC(big_m = :user, integer_objective = true))
objective_value(model)    # 7.0

# time limit and threads
optimize!(model, BlC(big_m = :user, integer_objective = true, time_limit = 60.0,
                     threads_master = 4, threads_sub = 2))

# single-level subsolvers, as for GBC (see GBC, Advanced usage)
set_subsolver(F1, customer_subsolver(c1))
set_subsolver(F2, customer_subsolver(c2))
optimize!(model, BlC(big_m = :user, integer_objective = true))
```

!!! tip "Set `integer_objective = true` if possible"
    If all objective values are integral, as in the running example, set
    `integer_objective = true`. JuBiC then rounds numerically integral values
    in the cut generation, which avoids most numerical trouble.

## BlC with automatic big-M

The same method, but BlC generates the cut coefficients automatically by
solving Lagrangian duals, so no big-M values are needed for the cuts. There is
no paper on this method yet; the current state and experiments are on the
[branch](https://github.com/vstadnichuk/JuBiC/tree/automated-benders-like-cut-generation-and-its-application-to-the-bilevel-network-design-problem).

**Requirements**
- Every follower has a JuMP model.
- Linking constraints in interdiction form ``y \le x`` with binary variables. General linking constraints are not accepted.
- A **bilevel subsolver** for every follower (see below).

**Example usage**

There are two possibilities for the bilevel subsolver. Either you use a
built-in one, or you implement your own (see below). There are two built-in
ones: `follower = :jump` is based on [BlC with user big-M](#BlC-with-user-big-M)
and therefore needs big-M values, and `follower = :mibs` uses
[MibS](#MibS). For example, the built-in subsolver `follower = :jump` is used
as follows:

```julia
model, x, y1, y2, F1, F2 = facility_model()
set_big_m(model, (a, follower) -> 10.0)        # used by the built-in subsolver
optimize!(model, BlC(big_m = :auto, follower = :jump))
objective_value(model)    # 7.0
```

You can also implement your own bilevel subsolver, which JuBiC then uses in the
separation when computing the Lagrangian duals. It solves the following
problem: given weights ``\alpha, \beta``, costs ``k_a \ge 0`` and a leader
decision ``\hat x``, block a set ``B`` of resources at cost ``k_a`` each such
that the weighted objective of the follower's optimal response is minimal. For
customer ``f`` of the running example, this is the bilevel problem

```math
\begin{aligned}
\min_{B,\,y}\quad & \alpha \sum_{a \in A} c^f_a y_a + \beta \sum_{a \in A} r_a y_a + \sum_{b \in B} k_b \\
\text{s.t.}\quad & B \subseteq \{a \in A : \hat x_a = 1\}, \\
& y \in \underset{\bar y \in \{0,1\}^A}{\arg\min} \Big\{ \sum_{a \in A} c^f_a \bar y_a \;:\;
  \sum_{a \in A} \bar y_a = 1,\; \bar y_a \le \hat x_a \;\, a \in A,\; \bar y_b = 0 \;\, b \in B \Big\}.
\end{aligned}
```

The implementation is very similar to the
[single-level subsolver for GBC](#GBC) above. The function receives the same
`FollowerQuery` and additionally reports the blocked resources in `blocked`.
The following function only demonstrates how to plug in your own combinatorial
algorithm; it is not meant to be computationally efficient. It enumerates all
blocking sets, and for each set, the customer chooses the cheapest remaining
facility:

```julia
function customer_bilevel_subsolver(c)  # c: the customer's preference costs
    return function (q::FollowerQuery)
        avail = [a for a in A if q.available[a]]
        best, best_value, best_blocked = nothing, Inf, Int[]
        # each bit of mask decides whether the corresponding available facility is blocked
        for mask in 0:(2^length(avail) - 1)
            blocked = [avail[i] for i in eachindex(avail) if (mask >> (i - 1)) & 1 == 1]
            allowed = setdiff(avail, blocked)
            isempty(allowed) && continue        # the customer needs an open facility
            a = allowed[argmin(c[allowed])]     # the customer's optimal choice
            # weighted objective of this choice plus the costs of the blocked facilities
            val = q.follower_weight * c[a] + q.leader_weight * r[a] +
                  sum((q.resource_costs[b] for b in blocked); init = 0.0)
            if val < best_value                 # keep the best blocking set so far
                best, best_value, best_blocked = a, val, blocked
            end
        end
        isnothing(best) && return infeasible_response()
        return FollowerResponse(used = Dict(a => a == best ? 1.0 : 0.0 for a in A),
                                blocked = best_blocked,
                                follower_objective = c[best], leader_objective = r[best])
    end
end

model, x, y1, y2, F1, F2 = facility_model()
set_bilevel_subsolver(F1, customer_bilevel_subsolver(c1))
set_bilevel_subsolver(F2, customer_bilevel_subsolver(c2))
# the default follower = :auto uses the bilevel subsolvers set above
optimize!(model, BlC(big_m = :auto, time_limit = 60.0, threads_master = 4, threads_sub = 2))
objective_value(model)    # 7.0
```

You guarantee that the returned ``y`` is optimal for the follower; JuBiC cannot
check it. The full contract is described in
[Custom subsolvers](custom_subsolvers.md).

## MibS

[MibS](https://github.com/coin-or/MibS) is the branch-and-cut solver for
mixed-integer bilevel problems of the COIN-OR project. JuBiC writes the model
in MibS' file format, with all followers merged into one lower level, and runs
the MibS binary.

**Requirements**
- A working MibS binary (installed through `MibS_jll`).
- Every follower has a JuMP model.
- All variables are integer. General linking constraints are passed to MibS as written (see [Linking](linking.md#General-linking-constraints)).

**Example usage**

```julia
model, x, y1, y2, F1, F2 = facility_model()
optimize!(model, MibS(time_limit = 60.0))
objective_value(model)
```

MibS returns only the objective value, so `value` is not available after a
MibS solve.

## StrongDuality

StrongDuality replaces every follower by its LP relaxation, the dual of this
LP, and a strong-duality constraint that forces the follower's solution to be
optimal. This gives one single-level MIP, which is solved directly. This
classic reformulation is described, for example, in the survey by Kleinert,
Labbé, Ljubić and Schmidt,
[*A Survey on Mixed-Integer Programming Techniques in Bilevel Optimization*](https://doi.org/10.1016/j.ejco.2021.100007)
(2021).

**Requirements**
- Every follower has a JuMP model.
- Linking constraints in interdiction form ``y \le x`` with binary leader variables. General linking constraints are transformed automatically (see [Linking](linking.md#General-linking-constraints) and [Transformation of Linking Constraints](linking_transformation.md)).
- Only with the setting `product = :big_m`: big-M values that bound the
  followers' dual variables, set with `set_big_m`. The default setting
  `product = :indicator` needs no big-M values.

**Example usage**

In the running example, each customer's problem assigns the customer to one
facility. Its LP relaxation is integral, so the reformulation is exact:

```julia
model, x, y1, y2, F1, F2 = facility_model()

# products of leader and dual variables as indicator constraints (default)
optimize!(model, StrongDuality(time_limit = 60.0, threads = 4))
objective_value(model)    # 7.0

# products as big-M constraints, with bounds on the dual variables
set_big_m(model, (a, follower) -> 10.0)
optimize!(model, StrongDuality(product = :big_m))
```

## BVH

BVH is the Benders subproblem decomposition of Byeon and Van Hentenryck,
[*Benders Subproblem Decomposition for Bilevel Problems with Convex Follower*](https://arxiv.org/abs/1902.04375)
(INFORMS Journal on Computing, 2022), for followers that are linear programs.
For every leader decision, it solves the follower LPs and a response problem
whose duals give a cut on the followers' contribution. The algorithm is
described on the [Core page](../core/bvh.md).

The form of the cuts is chosen per follower:

- **With big-M values** ([`set_big_m`](@ref)): the classical form. The values
  bound the duals of the follower's linking constraints, and the master
  contains the follower's LP dual. This needs linking constraints of the form
  ``y \le x``.
- **Otherwise:** the no-good form, with an upper bound ``M_k`` on the follower
  objective. Set it with `set_follower_bound`; otherwise BVH computes it from
  the follower LP.

Followers that share [coupling constraints](coupling.md) are separated together
as one follower.

**Requirements**
- Every follower is an LP: all follower variables are continuous. A linking constraint ``y_a \le x_a`` may have a continuous ``y_a``.
- All leader variables in linking constraints are binary. General linking constraints are used as written.
- To use custom subsolvers, give the linking constraints in the form ``y \le x``. The subsolver only computes ``O_k``, with the query weights ``\alpha = 1``, ``\beta = 0``, ``k = 0``.

**Parameters** (besides the common ones)
- `partial_decomposition = true`: copy the follower constraints into the master.
- `pareto = :none`: Pareto selection of the cuts, `:core_point` (largest cut value at a core point) or `:coefficients` (small cut coefficients).

**Example usage**

The running example with continuous follower variables:

```julia
model = JuBiCModel()
@variable(Upper(model), x[A], Bin)
@constraint(Upper(model), sum(x[a] for a in A) >= 2)
F1 = Follower(model, "Customer1")
@variable(F1, 0 <= y1[A] <= 1)
@constraint(F1, sum(y1[a] for a in A) == 1)
@objective(F1, Min, sum(c1[a] * y1[a] for a in A))
@linking(F1, [a in A], y1[a] <= x[a])
F2 = Follower(model, "Customer2")
@variable(F2, 0 <= y2[A] <= 1)
@constraint(F2, sum(y2[a] for a in A) == 1)
@objective(F2, Min, sum(c2[a] * y2[a] for a in A))
@linking(F2, [a in A], y2[a] <= x[a])
@objective(Upper(model), Min,
    sum(d[a] * x[a] for a in A) + sum(r[a] * (y1[a] + y2[a]) for a in A))

# no-good form
optimize!(model, BVH(time_limit = 60.0, threads_master = 4))
objective_value(model)    # 7.0

# bounds M_k on the follower objectives
set_follower_bound(F1, 3.0)
set_follower_bound(F2, 3.0)

# separate the followers in parallel, without follower constraints in the master
optimize!(model, BVH(parallel_separation = true, parallel_subsolvers = 2,
                     partial_decomposition = false))

# classical form: bounds on the duals of the linking constraints
set_big_m(F1, a -> 10.0)
set_big_m(F2, a -> 10.0)
optimize!(model, BVH(pareto = :core_point))
solver_statistics(model).data["BVHDualBoundFollowers"]    # "Customer1, Customer2"
```
