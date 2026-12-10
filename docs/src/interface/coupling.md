# Coupling Constraints

Coupling constraints are leader constraints that contain follower variables,
possibly of several followers. In general, a coupling constraint is a linear
constraint

```math
\sum_i b_i \, x_i + \sum_f \sum_j a^f_j \, y^f_j \;\square\; c,
\qquad \square \in \{\le, \ge, =\},
```

in leader variables ``x_i`` and variables ``y^f_j`` of the followers ``f``,
with at least one follower variable.

The followers do not see coupling constraints. They restrict which optimal
follower responses the leader may choose: a leader decision is feasible only if
the followers have optimal responses that satisfy all coupling constraints, and
among those, the best one for the leader is chosen (optimistic setting).

## `@coupling`

```julia
@coupling(model, y1[2] + y2[3] <= 1 + x[1])
```

declares a coupling constraint. The sense is `<=`, `>=` or `==`. With an index
set, one constraint per index is declared:

```julia
@coupling(model, [a in A], y1[a] + y2[a] <= 1 + x[a])
```

A coupling constraint must contain at least one follower variable; use
`@constraint(Upper(model), ...)` for constraints in leader variables only. A
leader constraint with follower variables added with `@constraint` is not
accepted (compatibility issue `:coupling_constraint`).

A single coupling constraint ``\text{func} \;\square\; 0``, with ``\square``
given as `:le`, `:ge` or `:eq`, can also be added with

```julia
add_coupling_constraint!(model, :capacity, y1[2] + y2[3] - 1 - x[1], :le)
```

where the second argument identifies the constraint in messages.
