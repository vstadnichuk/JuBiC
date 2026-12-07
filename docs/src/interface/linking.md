# Linking

Followers depend on the leader **only through linking constraints**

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
`[a = A]` or `[a ∈ A]`. The left side must be a variable of follower `F`, the
right side a leader variable. Both must be binary. This is checked by the
compatibility check (issue `:nonbinary_linking`).

Followers can be linked to different subsets of resources:

```julia
for u in users
    F = Follower(model, u.name)
    @variable(F, flow[arcs], Bin)
    # ...
    @linking(F, [a in decision_arcs], flow[a] <= x[a])
end
```

## `add_linking!`

The function form takes containers or functions indexable by the resources:

```julia
add_linking!(F, A, y, x)                                  # y[a] <= x[a]
add_linking!(F, A, Dict(a => y[a] for a in A), a -> x[a])
```
