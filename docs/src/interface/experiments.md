# Running Large-Scale Experiments

If you want to solve a benchmark set of instances with several solvers, use
`run_experiments`. It solves every model with every solver and writes one row
per run to a CSV file.

## Example

The following example solves all BOBILib instances in the folder `instances`
with GBC (with two Pareto-cut settings) and MibS, each with a time limit of one
hour:

```julia
using JuBiC

# one model factory per instance
models = [
    splitext(file)[1] => () -> read_bobilib(
        joinpath("instances", file),
        joinpath("instances", splitext(file)[1] * ".aux"),
    )
    for file in readdir("instances") if endswith(file, ".mps")
]

solvers = [
    "gbc" => GBC(time_limit = 3600),
    "gbc_pareto_both" => GBC(time_limit = 3600, pareto = PARETO_OPTIMALITY_AND_FEASIBILITY),
    "mibs" => MibS(time_limit = 3600),
]

df = run_experiments(models, solvers; folder = "results/bobilib")
```

The models are given as factories, i.e. functions without arguments that build
the model. A factory is called once per run, so only one model is in memory at
a time. It may also return a tuple `(model, metadata)`; the entries of the
dictionary `metadata` are added to the row with the prefix `instance_`, for
example the instance size.

Solvers can also be given as configuration dictionaries, which are read with
[`solver_from_config`](io.md#Solvers-from-configuration-data), for example
`"gbc_pareto_both" => Dict("solver" => "GBC", "pareto" => "Both")`.

## The summary file

After every run, a row is added to `folder/batch_summary.csv`, and
`run_experiments` returns the summary as a `DataFrame`. A row contains

- `experiment_id` (`"<model>/<solver>"`), `model`, `solver`, and `solver_type`,
- the solver parameters, with the prefix `param_`,
- `status` (the [termination status](results.md#Statuses)), `objective_value`, and `error`,
- all statistics collected by the solver.

The statistics differ between the solvers; they are listed in
[Collected Statistics](../benchmark/statistics.md).

A model that is incompatible with a solver gets status `INVALID_MODEL`; a
factory or solver that throws gets status `OTHER_ERROR`, with the message in
`error`. In both cases, the remaining runs continue.

## Interrupted experiments

The summary is written atomically after every run. In addition, JuBiC keeps a
backup `batch_summary.csv.bak` (refreshed every hour) and a snapshot
`batch_summary__snapshot_<timestamp>.csv` (once a day).

If an experiment is interrupted, call `run_experiments` again with the same
arguments: runs whose `experiment_id` is already in the summary are skipped.
With `resume = false`, all runs are repeated and the existing summary is
renamed to `batch_summary__previous_<timestamp>.csv`.

## Output files

With `write_logs = true`, the output files of each run (models, logs, cuts) are
kept in `folder/runs/<model>/<solver>`. Otherwise, this folder is removed after
the run.

!!! note
    The runs are executed one after another. Use the
    [parallelization parameters](parallelization.md) of the solvers to use
    several threads within a run.
