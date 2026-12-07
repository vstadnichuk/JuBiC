# Example: The Facility Problem (Expert API)

The [Expert API](expert_api.md) page gives the mathematics,
model construction, and GBC/MiBS solve routes for the facility problem. The
standalone [example1.jl](../core/example1.jl) builds that model and solves it
with GBC.

From the repository root, with a Gurobi license:

```sh
julia --project=. docs/src/core/example1.jl
```

The expected objective is 7, up to numerical tolerance. Output is created in a
unique repository-local scratch folder; no pre-existing logs are required.
