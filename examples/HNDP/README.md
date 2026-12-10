# Network design examples

Start Julia from the repository root with `julia --project=.`. The example APIs
are loaded with `include`; they are not package exports.

| File | Content |
|---|---|
| `hndp_generator.jl` | `generate_network_instance(spec)`: the instance generator, see [NETWORK_GENERATION.md](NETWORK_GENERATION.md) |
| `hndp_network_generation.jl`, `hndp_instances.jl` | helpers of the generator, saving and reading instances, the instance types |
| `hndp_interface.jl` | `build_hndp_model(hndp)`: the bilevel model (arc formulation) in Interface syntax |
| `hndp_path_model.jl` | `build_hndp_path_model(hndp)`: the bilevel model with enumerated paths |
| `run_hndp_experiments.jl` | batch experiments with `run_experiments` |
| `hndp_model_generation.jl`, `hndp_astar_wrapper.jl` | path enumeration, big-M rules, and the A* search used by the models |

## Batch experiments

`run_hndp_experiments.jl` solves generated or saved instances in the arc and/or
path formulation with the Interface solvers. The configuration contains the
instances, the formulations, and a `solvers` object read with
`solver_from_config`:

```sh
julia --project=. examples/HNDP/run_hndp_experiments.jl examples/HNDP/hndp_experiments_example.json tmp/hndp_example
```

Append `--dry-run` to count the runs. The results are written to
`<output_folder>/batch_summary.csv`; running the script again resumes an
interrupted batch.

## Tests

```sh
julia --project=. test/runtests.jl networks
```

The group has three files: `hndp_generator_tests.jl` (`networks/generator`),
`hndp_arc_model_tests.jl` (`networks/arc_model`), and `hndp_path_model_tests.jl`
(`networks/path_model`); `hndp_tests_common.jl` holds the toy instances.
