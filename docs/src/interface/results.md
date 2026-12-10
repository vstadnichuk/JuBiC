# Solving and Results

## `optimize!`

```julia
optimize!(model)            # with the selected solver (default GBC())
optimize!(model, solver)    # with an explicit solver
```

`optimize!` performs three steps:

1. **Check** compatibility of the model with the solver. Warnings are logged.
   If the model is incompatible, nothing is solved and the termination status
   is `INVALID_MODEL`.
2. **Compile** copies of the level models into the solver's objects. The
   copies are required because many of JuBiC's internal solvers modify the
   models they work on. Your model is never modified, so you can, for example,
   solve the same model with several solvers.
3. **Solve** with the Core or AddOn solver and collect the results.

A model without followers is solved as its leader problem, a single-level MIP,
with the solver's MIP solver, time limit, and output settings (warning
`:no_followers`).

`optimize!` does not throw for structural problems or solver failures. It
returns a `JuBiCResult` and stores it in the model, replacing the result of
the previous solve. Check the status before reading values.

## Statuses

JuBiC uses the
[termination statuses of MathOptInterface](https://jump.dev/MathOptInterface.jl/stable/reference/models/#MathOptInterface.TerminationStatusCode),
as JuMP does:

```julia
termination_status(model)
```

| Status | Meaning |
|---|---|
| `OPTIMIZE_NOT_CALLED` | `optimize!` was not called yet |
| `OPTIMAL` | Solved to optimality |
| `LOCALLY_SOLVED` | Feasible solution, optimality not proven |
| `TIME_LIMIT` | Time limit reached (master or a subsolver) |
| `INFEASIBLE` | Proven infeasible |
| `INFEASIBLE_OR_UNBOUNDED` | Proven infeasible or unbounded |
| `DUAL_INFEASIBLE` | Proven unbounded |
| `NUMERICAL_ERROR` | Stopped or qualified because of numerical issues |
| `INTERRUPTED` | Interrupted |
| `MEMORY_LIMIT` | Memory limit reached |
| `OTHER_ERROR` | The solver failed, or terminated without a solution |
| `INVALID_MODEL` | The model does not fit the solver; nothing was solved |

How the solvers' own status strings map to these statuses is described in
[Numerics and status codes](../core/numerics_and_status.md).

## Values

You can access the solution similarly to a JuMP model. The only difference is
that `value` takes the model as its first argument:

```julia
objective_value(model)      # in the sense you wrote (Min or Max)
value(model, x[1])          # a variable
value(model, x)             # a container of variables
value(model, x[1] + 2y[1])  # an affine expression
has_values(model)           # whether leader values are available
solve_time(model)           # seconds reported by the solver
```

!!! warning "Follower values are recomputed"
    Most of JuBiC's solvers only compute a solution of the leader. The
    follower values are computed when you call `value` on a follower variable,
    which may take additional computation time. JuBiC solves the follower's
    JuMP model for the leader solution and returns the optimistic response:
    among the follower-optimal solutions, the best one for the leader. With
    [coupling constraints](coupling.md), all followers are computed together
    so that their responses satisfy them. This is not available for followers
    with a custom subsolver. `MibS` returns no
    variable values at all.

Additional information is available through `compatibility_report(model)` and
`solver_statistics(model)`. The statistics depend on the solver; they are
listed in [Collected Statistics](../benchmark/statistics.md). Output files and logs are set with the `output` parameter (see
[Parameters](parameters.md#Output)).