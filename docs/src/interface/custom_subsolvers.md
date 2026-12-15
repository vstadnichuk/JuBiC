# Custom Subsolvers

As described on the [Solvers](solvers.md#GBC) page, you can provide a function
that represents a follower's problem instead of its MIP formulation. This page
describes the syntax of these functions.

## Single-level subsolvers

A single-level subsolver is set with `set_subsolver` and has the following
form:

```julia
function my_subsolver(q::FollowerQuery)
    # solve the problem below
    return FollowerResponse(used = ..., follower_objective = ..., leader_objective = ...)
end

set_subsolver(F, my_subsolver)
```

**Input.** The function solves the problem

```math
\begin{aligned}
\min_{y}\quad & \alpha\, c(y) + \beta\, r(y) + \sum_{a \in A} k_a\, y_a \\
\text{s.t.}\quad & y \in Y, \\
& y_a \le \hat x_a \quad a \in A,
\end{aligned}
```

where ``Y`` is the follower's feasible set, ``c`` the follower objective,
``r`` the follower's part of the leader objective, and ``y_a`` the linking
variable of resource ``a``. The query `q` contains the data of this problem:

- ``\alpha`` = `q.follower_weight` and ``\beta`` = `q.leader_weight`,
- ``k_a`` = `q.resource_costs[a]`,
- ``\hat x_a = 1`` if and only if `q.available[a]` is `true`,
- `q.time_limit`: the time in seconds the function may use. If it is exceeded,
  throw a `JuBiC.TimeoutException("message")`.

The solvers send the following queries:

| purpose | ``\alpha`` | ``\beta`` | ``k`` | available |
|---|---|---|---|---|
| follower response to a leader decision | 1 | 0 | 0 | ``\hat x`` |
| lower bound of the follower's leader contribution | 0 | 1 | 0 | all |
| GBC pricing, optimality cuts | ``\ge 0`` | 1 | ``\ge 0`` | all |
| GBC pricing, feasibility cuts | 0 | 0 | ``\ge 0`` | all |

Currently, ``\beta`` is always 0 or 1. If the function cannot answer the
feasibility-cut queries, set it with
`set_subsolver(F, my_subsolver; zero_leader_weight = false)`. GBC then builds
feasibility cuts without leader weight 0 (see
[Connector LP](../core/connector/index.md)).

**Return value.** The function returns an optimal solution ``y`` as a
`FollowerResponse` with

- `used`: a `Dict` from **every** resource ``a`` of the follower to the value
  of ``y_a``,
- `follower_objective`: the value ``c(y)``,
- `leader_objective`: the value ``r(y)``.

If the problem is infeasible, the function returns `infeasible_response()`
instead, a `FollowerResponse` that marks the query as infeasible.

!!! warning "Return an optimal solution"
    The function must compute an optimal solution of the problem above. If it
    returns a non-optimal solution, for example one computed by a heuristic,
    the behavior of the solver is undefined.

## Bilevel subsolvers

As described for [BlC with automatic big-M](solvers.md#BlC-with-automatic-big-M),
you can also provide a bilevel subsolver. It is set with
`set_bilevel_subsolver` and has the same function type as a single-level
subsolver:

```julia
function my_bilevel_subsolver(q::FollowerQuery)
    # solve the problem below
    return FollowerResponse(used = ..., blocked = ..., follower_objective = ..., leader_objective = ...)
end

set_bilevel_subsolver(F, my_bilevel_subsolver)
```

**Input.** The function solves the bilevel problem

```math
\begin{aligned}
\min_{B,\, y}\quad & \alpha\, c(y) + \beta\, r(y) + \sum_{b \in B} k_b \\
\text{s.t.}\quad & B \subseteq \{a \in A : \hat x_a = 1\}, \\
& y \in \underset{\bar y \in Y}{\arg\min} \Big\{ c(\bar y) \;:\;
  \bar y_a \le \hat x_a \;\, a \in A,\; \bar y_b = 0 \;\, b \in B \Big\},
\end{aligned}
```

with the same data in `q` as above. Here the weights ``\alpha`` and ``\beta``
may also be negative.

**Return value.** The same `FollowerResponse` as above, where additionally
`blocked` contains the resources in ``B``.

!!! warning "Return an optimal solution"
    The function must compute an optimal solution of the bilevel problem above;
    in particular, ``y`` must be optimal for the follower. If it returns a
    non-optimal solution, for example one computed by a heuristic, the behavior
    of the solver is undefined.

## Expert API

`set_subsolver` and `set_bilevel_subsolver` are compiled into a
`SubSolverOracle`, a Core `SubSolver`. You can also use it directly with the
[expert API](../core/expert_api.md):
`SubSolverOracle(name, resources, single_level_function, bilevel_function; zero_leader_weight = true)`,
where either function may be `nothing`. For full control over every
subsolver call, implement the [abstract subsolver interface](../core/subsolvers.md).
