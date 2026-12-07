# Getting Started

This page shows the first steps with JuBiC. It assumes that JuBiC is
[installed](../index.md#Installation) and that you know some
[JuMP](https://jump.dev/JuMP.jl/stable/).

Assume we want to solve the following bilevel optimization problem. A company
(the leader) decides which of three facilities ``A = \{1, 2, 3\}`` to open, and
must open at least two of them. Then each of two customers (the followers)
chooses exactly one open facility, the one they prefer most. The company pays
an opening cost ``d_a`` for every open facility and a service cost ``r_a`` for
every customer served at facility ``a``. Customer ``f`` has the preference
costs ``c^f_a``.

| Facility ``a`` | 1 | 2 | 3 |
|---|---|---|---|
| Opening cost ``d_a`` | 1 | 1 | 1 |
| Service cost ``r_a`` | 5 | 1 | 4 |
| Preference cost ``c^1_a`` of customer 1 | 1 | 2 | 3 |
| Preference cost ``c^2_a`` of customer 2 | 3 | 2 | 1 |

```math
\begin{aligned}
\min_{x,\,y^1,\,y^2}\quad & \sum_{a \in A} d_a x_a + \sum_{f=1}^{2} \sum_{a \in A} r_a y^f_a \\
\text{s.t.}\quad & \sum_{a \in A} x_a \ge 2, \qquad x \in \{0,1\}^A, \\
& y^f \in \underset{\bar y \in \{0,1\}^A}{\arg\min} \Big\{ \sum_{a \in A} c^f_a \bar y_a \;:\;
  \sum_{a \in A} \bar y_a = 1,\; \bar y_a \le x_a \quad a \in A \Big\}
  \qquad f = 1, 2.
\end{aligned}
```

## Modeling it with JuBiC

First, we load JuBiC and JuMP and define the data. `A` is the set of
resources, here the facilities, that the leader can make available:

```julia
using JuBiC, JuMP

A  = 1:3
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2
```

A `JuBiCModel` is the abstract representation of the bilevel problem in JuBiC.
It holds the leader and all followers:

```julia
model = JuBiCModel()
```

The leader's variables and constraints are added to `Upper(model)`, which you
use like a JuMP model:

```julia
@variable(Upper(model), x[A], Bin)
@constraint(Upper(model), sum(x[a] for a in A) >= 2)
```

**Follower 1.** `Follower(model, name)` adds a follower to the model and
returns it. Like `Upper(model)`, the follower is used like a JuMP model: we
add its variables, its constraints and its objective with the usual JuMP
macros.

```julia
F1 = Follower(model, "Customer1")
@variable(F1, y1[A], Bin)
@constraint(F1, sum(y1[a] for a in A) == 1)
@objective(F1, Min, sum(c1[a] * y1[a] for a in A))
```

The follower depends on the leader only through the **linking constraints**
``y^1_a \le x_a``: the customer can only use an open facility. They are added
with `@linking`, which has the same syntax as `@constraint`. The only
difference is that `@constraint` is meant for constraints within one level,
while `@linking` couples variables of different levels, here the follower's ``y^1_a``
with the leader's ``x_a``:

```julia
@linking(F1, [a in A], y1[a] <= x[a])
```

**Follower 2** is modeled in the same way:

```julia
F2 = Follower(model, "Customer2")
@variable(F2, y2[A], Bin)
@constraint(F2, sum(y2[a] for a in A) == 1)
@objective(F2, Min, sum(c2[a] * y2[a] for a in A))
@linking(F2, [a in A], y2[a] <= x[a])
```

Finally, we set the leader's objective. It may contain follower variables:

```julia
@objective(Upper(model), Min,
    sum(d[a] * x[a] for a in A) + sum(r[a] * (y1[a] + y2[a]) for a in A))
```

## Solving it and reading the results

We solve the model with `optimize!`:

```julia
optimize!(model, GBC(integer_objective = true))
```

`GBC` is JuBiC's default solver: `optimize!(model)` without a solver uses
`GBC()`. The [Solvers](solvers.md) page describes the alternatives. Here we
pass the solver explicitly to set one of its parameters:
`integer_objective = true` tells the solver that all objective values are
integral. With this additional information, JuBiC can apply automatic
preprocessing and improvements, which especially improve numerical stability
(see [GBC](solvers.md#GBC)).

After solving, we can query the status and the objective value:

```julia-repl
julia> termination_status(model)
OPTIMAL::TerminationStatusCode = 1

julia> objective_value(model)
7.0
```

The values of the leader and follower variables are queried with
`value(model, variable)`:

```julia-repl
julia> value(model, x)
1-dimensional DenseAxisArray{Float64,1,...} with index sets:
    Dimension 1, 1:3
And data, a 3-element Vector{Float64}:
 0.0
 1.0
 1.0

julia> value(model, y1)
1-dimensional DenseAxisArray{Float64,1,...} with index sets:
    Dimension 1, 1:3
And data, a 3-element Vector{Float64}:
 0.0
 1.0
 0.0

julia> value(model, y2)
1-dimensional DenseAxisArray{Float64,1,...} with index sets:
    Dimension 1, 1:3
And data, a 3-element Vector{Float64}:
 0.0
 0.0
 1.0
```

The company opens facilities 2 and 3. Customer 1 then uses facility 2 and
customer 2 uses facility 3, for a total cost of ``2 + 1 + 4 = 7``.
