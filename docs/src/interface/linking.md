# Linking

Linking constraints are follower constraints that contain leader variables. The
basic form, used by most JuBiC algorithms, is the interdiction constraint

```math
y^f_a \le x_a \qquad a \in A_f,
```

where ``x_a`` is a binary leader variable and ``y^f_a`` a binary variable of
follower ``f``. The index ``a`` is called a **resource**: the leader decides
whether resource ``a`` is available (``x_a = 1``), and the follower may only use
it if it is. Resource keys can be any Julia values (integers, symbols, tuples
such as arcs `(i, j)`, ...).

## `@linking`

```julia
@linking(F, [a in A], y[a] <= x[a])
```

declares one linking constraint per `a in A`. The index set may also be written
`[a = A]` or `[a ∈ A]`. The left side is a binary variable of follower `F`, the
right side a binary leader variable.

Followers can be linked to different subsets of resources:

```julia
for u in users
    F = Follower(model, u.name)
    @variable(F, flow[arcs], Bin)
    # ...
    @linking(F, [a in decision_arcs], flow[a] <= x[a])
end
```

## General linking constraints

The JuBiC interface also allows more general linking constraints than
interdiction constraints: any linear constraint

```math
\sum_j a_j \, y^f_j + \sum_i b_i \, x_i \;\square\; c,
\qquad \square \in \{\le, \ge, =\},
```

in variables ``y^f_j`` of follower ``f`` and leader variables ``x_i`` of any
type. A linking constraint must contain both leader and follower variables;
use `@constraint` to add constraints to the leader or a follower alone.
Examples:

```julia
@linking(F, [a in A], 2y[a] <= 3x[a])                    # scaled
@linking(F, [a in A], y[a] == x[a])                      # equality
@linking(F, [a in A], y[a] <= 1 - x[a])                  # interdiction of the complement
@linking(F, [a in A], sum(z[a, k] for k in K) <= 4x[a])  # several follower variables
@linking(F, [a in A], y[a] <= x[a] + w[a])               # several leader variables
```

!!! info "Solver support"
    Not all JuBiC solvers support general linking constraints. A solver that
    does not support a linking constraint tries to reformulate it automatically
    into a supported form; see
    [Transformation of Linking Constraints](linking_transformation.md).
    Otherwise, the model is not solved: `optimize!` returns the status
    `INVALID_MODEL`, and the compatibility report names the issue, for example
    `:nonbinary_linking` for a non-binary leader variable under GBC.

## `add_linking!` and `add_linking_constraint!`

The function form takes containers or functions indexable by the resources:

```julia
add_linking!(F, A, y, x)                                  # y[a] <= x[a]
add_linking!(F, A, Dict(a => y[a] for a in A), a -> x[a])
```

A single general linking constraint ``\text{func} \;\square\; 0`` for resource
`a`, with ``\square`` given as `:le`, `:ge` or `:eq`, is added with

```julia
add_linking_constraint!(F, a, 2y[a] - 3x[a], :le)         # 2y[a] <= 3x[a]
```
