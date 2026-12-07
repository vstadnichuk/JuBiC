# Models and Levels

## The model

A `JuBiCModel` represents one bilevel problem: a leader and any number of
followers.

```julia
using JuBiC, JuMP
model = JuBiCModel()
```

Unlike a JuMP `Model`, a `JuBiCModel` has no optimizer attached. The solver is
chosen when solving (see [Solvers](solvers.md)), so the same model can be
solved with several solvers.

Internally, a `JuBiCModel` holds **one plain JuMP model per level**: one for the
leader and one for each follower. When solving, JuBiC compiles *copies* of
these models into solver-specific objects, so solving never modifies your model.

## Levels

The syntax is very similar to
[BilevelJuMP](https://github.com/joaquimg/BilevelJuMP.jl): you add variables
not to the `JuBiCModel` directly, but to a *level*, which you use like a JuMP
model in the JuMP macros.

| Level | Created with | Contents |
|---|---|---|
| Leader | `Upper(model)` | leader variables, leader constraints, leader objective |
| Follower | `Follower(model, name)` | that follower's variables, constraints, and objective |
| Single follower | `Lower(model)` | shorthand for `Follower(model, "default")` |

```julia
@variable(Upper(model), x[1:3], Bin)

F1 = Follower(model, "user 1")
@variable(F1, y[1:3], Bin)

F2 = Follower(model, :user2)       # names may be anything; they are converted to strings
@variable(F2, y[1:3], Bin)         # the same name in another follower is fine
```

`Follower(model, name)` creates the follower on first use and returns the same
follower on later calls. `followers(model)` returns all followers in creation
order.

Each level has its own namespace for named objects, so two followers can both
have a variable `y`. Look them up on the level:

```julia
Upper(model)[:x]     # the leader's x
F1[:y]               # follower "user 1"'s y
```

`Upper` and `Lower` are the functions of BilevelJuMP, extended for
`JuBiCModel`. Loading both packages causes no name clash.
