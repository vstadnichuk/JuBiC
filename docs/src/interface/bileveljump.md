# Conversion to BilevelJuMP

A `JuBiCModel` can be converted into a
[`BilevelJuMP.BilevelModel`](https://joaquimg.github.io/BilevelJuMP.jl/stable/)
with `to_bileveljump`:

```julia
using JuBiC, JuMP, BilevelJuMP, Gurobi

model = JuBiCModel()
@variable(Upper(model), x[1:2], Bin)
F = Lower(model)
@variable(F, 0 <= y[1:2] <= 1)
@constraint(F, budget, y[1] + y[2] <= 1)
@linking(F, [a in 1:2], y[a] <= x[a])
@objective(F, Max, y[1] + 2y[2])
@objective(Upper(model), Min, -x[1] - x[2] + 3y[2])

bm, refs = to_bileveljump(model, Gurobi.Optimizer; mode = BilevelJuMP.SOS1Mode())
BilevelJuMP.set_dual_upper_bound_hint(refs[budget], 10.0)
optimize!(bm)
objective_value(bm)                              # -1.0
value.(refs[x])                                  # [1.0, 0.0]
```

The arguments after the model are passed to `BilevelModel(...)`.

## The map `refs`

| Query | Result |
| --- | --- |
| `refs[x]` | BilevelJuMP variable of `x` (also containers) |
| `refs[c]` | BilevelJuMP constraint of the leader or follower constraint `c` |
| `linking_constraint(refs, F, a)` | lower-level constraint of the linking of follower `F` (or its name) for resource `a` |
| `refs.coupling` | `key => constraint` pairs of the coupling constraints, in the order of declaration |

The key of a coupling constraint is the index `i` of `@coupling(model, [i in I], ...)`,
the `key` passed to `add_coupling_constraint!`, and `nothing` for
`@coupling(model, lhs <op> rhs)`. Keys need not be unique, so a coupling
constraint is looked up by its key or by its position:

```julia
@coupling(model, [i in 1:3], y1[i] + y2[i] <= 1 + x[i])
bm, refs = to_bileveljump(model)
c2 = only(c for (key, c) in refs.coupling if key == 2)
first_coupling = refs.coupling[1].second
```
