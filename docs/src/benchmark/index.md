# JuBiC Benchmark

JuBiC Benchmark contains the tools for running computational experiments with
JuBiC's solvers: running many instance × solver combinations and recording the
statistics of every run.

## Batch runner

The generic batch runner reads a JSON configuration with a `common` block and a
list of `experiments`. It solves every experiment for every instance factory and
writes one row per run to `batch_summary.csv`:

```julia
results = solve_batch!(
    ["gbc_instance" => build_gbc_instance, "blc_instance" => build_blc_instance],
    "batch_config.json",
)
```

```json
{
  "output_folder_path": "logs/batch_runs",
  "common": { "mip_solver": "Gurobi", "runtime": 3600, "threads_master": 1, "threads_sub_con": 1 },
  "experiments": [
    { "name": "gbc_simple", "instance_name": "gbc_instance", "pareto": "OPT", "warmstart": true },
    { "name": "blc_simple", "instance_name": "blc_instance" }
  ]
}
```

The instance factories are passed as `name => factory` pairs. A Core instance
is built for one solver: a factory that returns a `Master` instance is solved
with `GBC`, one that returns a `BlCMaster` instance with `BlC`. The batch runner
therefore infers the solver from the type of the instance's master, and an
experiment only provides the solver's parameters (for example `runtime`,
`pareto`, `bigMwithLC`, `threads_sub_con`). By default, every experiment runs
for every factory. Since GBC parameters such as `pareto` are meaningless for a
BlC instance, `instance_name` assigns an experiment to the factory with this
name. In the example above, `gbc_simple` runs only on `gbc_instance`, and
`blc_simple` only on `blc_instance`.

Each factory is called only for the run being executed, so only one instance
is in memory at a time. Per run, the resolved configuration is stored as
`resolved_experiment.json` next to the solver output. A row is added to
`batch_summary.csv` after every run, with the same backups and snapshots as
described for [Interface experiments](../interface/experiments.md#Interrupted-experiments).
A summary of an earlier batch in the same folder is renamed to
`batch_summary__previous_<timestamp>.csv`.

`solve_instance!(factory, config_path, experiment_name)` runs a single named
experiment from such a configuration.

## Interface experiments

With the [Interface](../interface/getting_started.md), the model is independent
of the solver, so every model can be solved with every solver. For this,
use [`run_experiments`](../interface/experiments.md). The statistics in the
rows of both runners are listed in [Collected Statistics](statistics.md).

## Application pipelines

The [HNDP benchmark pipeline](../networks/benchmarks.md) in JuBiC Networks
builds on these tools for large sweeps over generated network instances,
including resumable runs, manifests, and plotting.