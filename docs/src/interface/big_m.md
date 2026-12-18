# Big-M Values for Benders-like Cuts

When you use [BlC with user big-M](solvers.md#BlC-with-user-big-M) (see the
survey by Kleinert, Labbé, Ljubić and Schmidt,
[*A Survey on Mixed-Integer Programming Techniques in Bilevel Optimization*](https://doi.org/10.1016/j.ejco.2021.100007)),
you need to provide the big-M values of the Benders-like cuts. For a leader
decision ``\hat x`` with optimal follower response ``\hat y`` of cost
``\hat c``, the cut of follower ``f`` is

```math
c^f(y) \le \hat c + \sum_{a \in A_f} M^f_a \, \hat y_a \, (1 - x_a),
```

with one big-M value ``M^f_a`` per follower ``f`` and resource ``a``. You set
them with a function, for the running example of the
[Solvers](solvers.md#Running-example) page, for instance as follows:

```julia
set_big_m(F1, (a, cost, x_values) -> maximum(c1) - cost)
set_big_m(F2, (a, cost, x_values) -> maximum(c2) - cost)
```

In general, the function is called as `big_m(a, cost, x_values)` with the
resource `a`, the follower's optimal cost ``\hat c`` and the leader decision
``\hat x`` (`x_values[a]`), and returns ``M^f_a``. If the values do not depend
on ``\hat c`` and ``\hat x``, there is a shortcut with the resource as the only
argument:

```julia
set_big_m(F1, a -> 10.0)
```

The values can also be set for all followers at once, with a function of the
resource and the follower's name. A value set for a single follower takes
precedence:

```julia
set_big_m(model, (a, follower_name) -> 10.0)
```

## Dual Bounds

[`StrongDuality(product = :big_m)`](solvers.md#StrongDuality) and
[`BVH`](solvers.md#BVH) use the same values as bounds
``|\lambda_a| \le M_a`` on the duals of the linking constraints ``y_a \le x_a``
of the follower LP. They call the function with the resource as the only
argument (`big_m(a)`, or `big_m(a, follower_name)` for the whole model).
BVH uses the no-good form of its cuts for a follower without such a method.
