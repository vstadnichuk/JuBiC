# Variables, Constraints, and Objectives

Inside a level (`Upper(model)` or a follower), the JuMP macros work as usual:
`@variable`, `@variables`, `@constraint`, `@constraints`, `@expression`, and
`@objective`.

## Variables

Any JuMP variable declaration is allowed: bounds, `Bin`, `Int`, containers,
anonymous variables.

```julia
@variable(Upper(model), x[a in A], Bin)
@variable(Upper(model), 0 <= budget_used <= 10)
@variable(F, flow[arcs], Bin)
@variable(F, slack >= 0)
```

The variables are ordinary JuMP `VariableRef`s of the level's JuMP model, so
expressions and JuMP functions such as `lower_bound(x)` work as usual.

## Constraints

A constraint belongs to the level it is added to and may only contain that
level's variables. As the followers are independent, each follower only has
access to its own variables and constraints.

```julia
@constraint(Upper(model), sum(x) <= 2)                  # leader constraint
@constraint(F, sum(flow[a] for a in out_arcs) == 1)     # follower constraint
```

JuBiC currently supports **linear constraints** (`<=`, `>=`, `==`, intervals)
and variable bounds and integrality.

Follower constraints containing leader variables are explained in
[Linking](linking.md), leader constraints containing follower variables in
[Coupling Constraints](coupling.md).

## Objectives

The syntax for setting objectives is the same as in JuMP:

```julia
@objective(F, Min, sum(cost[a] * flow[a] for a in arcs))        # follower objective
```

The leader objective may also contain follower variables:

```julia
@objective(Upper(model), Min, sum(price[a] * x[a] for a in A)
                              + sum(risk[a] * flow[a] for a in arcs))
```

Currently, only linear objectives are supported. JuBiC solves the
**optimistic** bilevel problem: if a follower has several optimal responses,
the one that is best for the leader is assumed.
