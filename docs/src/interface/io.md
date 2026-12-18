# File Input and Output

JuBiC can read and write models and solver settings in a few standard
formats, which is useful for benchmark libraries and experiment pipelines.

## Solvers from configuration data

Solvers can be built from dictionaries, for example parsed JSON configuration
files, with `solver_from_config`. The entry `"solver"` names the solver; all
other entries are passed as keyword arguments:

```julia
solver = solver_from_config(Dict("solver" => "GBC", "time_limit" => 60, "pareto" => "None"))
optimize!(model, solver)
```

Strings are converted where needed: `"pareto"` accepts `"None"`, `"OPT"` and `"Core"`
(and the legacy `"Both"`), for BVH `"none"`, `"core_point"` and `"coefficients"`; `"big_m"`,
`"follower"`, `"product"` and `"connector"` are converted to symbols.
Additional names can be registered with `register_solver!`. This is useful in
experiment pipelines, where configuration files select solvers by name: a
registered name can stand for a preconfigured variant or your own solver type,
whose parameters are then defined in one place instead of in every file.

```julia
register_solver!("GBC-fast", (; kwargs...) -> GBC(; time_limit = 60.0, kwargs...))
solver = solver_from_config(Dict("solver" => "GBC-fast"))
```

## Reading BOBILib

JuBiC also supports the format of the
[Bilevel Optimization (Benchmark) Instance Library (BOBILib)](https://bobilib.org).
`read_bobilib` reads an instance, given as an MPS and an AUX file, into a
`JuBiCModel` with one follower:

```julia
model = read_bobilib("example2.mps", "example2.aux")
optimize!(model, GBC(integer_objective = true))
objective_value(model)                           # 1.0
value(model, variable_by_name(model, "X1"))      # look up variables by their name in the files
```

Follower rows that contain leader variables become
[general linking constraints](linking.md#General-linking-constraints), stored
as written with the row name as resource key. Which solvers accept them is
listed in their requirements on the [Solvers](solvers.md) page. Follower rows
with only leader variables become leader constraints, and leader rows with
follower variables become [coupling constraints](coupling.md).

## Writing BOBILib

An existing JuBiC model can also be written in the BOBILib format:

```julia
model, x, y1, y2, F1, F2 = facility_model()      # see Solvers
mps_file, aux_file = write_bobilib(model, "facility"; folder = "instances")
```

If there are several followers, they are aggregated into one follower. For the
facility model, this gives the files
[facility.mps](../assets/facility.mps) and
[facility.aux](../assets/facility.aux).
