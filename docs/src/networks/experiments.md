# Batch Experiments

We show how to run a batch of experiments on generated network design instances
with the [instance generator](instances.md) and the benchmark functionality
[`run_experiments`](../interface/experiments.md) of JuBiC. From the repository
root, run

```sh
julia --project=. examples/HNDP/run_hndp_experiments.jl examples/HNDP/hndp_experiments_example.json results/hndp
```

The run uses the parameters defined in
`examples/HNDP/hndp_experiments_example.json`:

```json
{
  "parameter_seeds": [0, 1],
  "instances": [
    {"name": "hazmat", "topology": "sioux_falls", "decision_arcs": 20,
     "nusers": 2, "construction_cost_max": 10},
    {"name": "competition", "topology": "sioux_falls", "layered": true,
     "risk": "negative", "beta": 0.8, "nusers": 2, "availability_budget_count": 10}
  ],
  "formulations": ["arc", "path"],
  "path_enumeration_time_limit": 60,
  "solvers": {
    "gbc": {"solver": "GBC", "time_limit": 60, "integer_objective": true},
    "blc": {"solver": "BlC", "big_m": "user", "time_limit": 60, "integer_objective": true},
    "sd": {"solver": "StrongDuality", "product": "big_m", "time_limit": 60}
  }
}
```

In the background, the script essentially executes the following code:

```julia
include("examples/HNDP/run_hndp_experiments.jl")

config = JSON.parsefile("examples/HNDP/hndp_experiments_example.json")
specs = network_instance_specs(config)
models = [
    "$(generate_network_instance_name(spec))/$(formulation)" =>
        hndp_model_factory(() -> generate_network_instance(spec), formulation)
    for spec in specs for formulation in config["formulations"]
]
solvers = [name => solver_from_config(s) for (name, s) in config["solvers"]]
run_experiments(models, solvers; folder = "results/hndp")
```

1. `JSON.parsefile` reads the configuration.
2. `network_instance_specs` expands the `"instances"` of the configuration with
   the `"parameter_seeds"` into one specification per instance (here 4).
3. For each instance and formulation, `hndp_model_factory` returns a function
   that generates the instance and builds its arc or path model when the runs
   of this model start.
4. `solver_from_config` creates the solvers GBC, BlC, and StrongDuality from the
   `"solvers"` entries.
5. `run_experiments` solves every model with every solver and writes one row per
   run to `results/hndp/batch_summary.csv`; running it again resumes an
   interrupted batch.
