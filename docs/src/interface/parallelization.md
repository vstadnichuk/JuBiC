# Parallelization

`GBC` and `BlC` solve a master problem and one subproblem per follower. Three
parameters control how many threads these solves use:

| Parameter | Default | Description |
|---|---|---|
| `threads_master` | `8` | Threads of the MIP solver for the master problem |
| `parallel_subsolvers` | `1` | Number of workers, i.e. followers separated at the same time |
| `threads_sub` | `8` | Threads of the MIP solver for each follower subproblem |

`parallel_subsolvers` only takes effect with `parallel_separation = true`.
Otherwise, the followers are separated one after another.

```julia
optimize!(model, GBC(
    threads_master = 4,
    parallel_separation = true,
    parallel_subsolvers = 3,
    threads_sub = 2,
))
```

Here, the master uses 4 threads, and up to 3 followers are separated at the same
time with 2 threads each.

## Thread budget

The total number of threads requested is

```math
\texttt{threads\_master} + \texttt{parallel\_subsolvers} \cdot \texttt{threads\_sub}.
```

In the example above, this is ``4 + 3 \cdot 2 = 10``. The cut-generating LPs of
`GBC` always use one thread each.

The workers run as Julia tasks, so Julia must be started with enough threads,
for example

```text
julia --threads 10
```

If the budget exceeds `Threads.nthreads()`, JuBiC warns but still uses the
requested settings. The thread counts of the MIP solver are passed to the
solver unchanged.

!!! note
    Each worker keeps its own copy of the follower state, so memory use grows
    with `parallel_subsolvers`. Lazy cuts are added to the master one callback
    at a time; only the separation of the followers runs in parallel.

`StrongDuality` solves a single MIP; its `threads` parameter sets the threads of
the MIP solver. See [Parameters](parameters.md) for all solver parameters.
