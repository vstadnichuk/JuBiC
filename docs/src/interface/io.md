# File Input and Output

JuBiC can read and write models and solver settings in a few standard
formats, which is useful for benchmark libraries and experiment pipelines.

## Solvers from configuration data

Solvers can be built from dictionaries, for example parsed JSON configuration
files, with `solver_from_config`. The entry `"solver"` names the solver; all
other entries are passed as keyword arguments:

```julia
solver = solver_from_config(Dict("solver" => "GBC", "time_limit" => 60, "pareto" => "Both"))
optimize!(model, solver)
```

Strings are converted where needed: `"pareto"` accepts `"None"`, `"OPT"` and
`"Both"`, and `"big_m"`, `"follower"` and `"product"` are converted to symbols.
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

BOBILib instances do not have to follow JuBiC's structure, where the follower
depends on the leader only through binary linking constraints. `read_bobilib`
converts a leader variable ``x`` in follower constraints as follows. For
binary ``x`` and ``y``, ``y \le C x`` with ``C \ge 1`` is equivalent to
``y \le x``, so the constant ``C`` can be dropped (likewise for ``1 - x``).

| Follower constraints with ``x`` | Conversion |
|---|---|
| ``y \le C x`` with ``C \ge 1`` and ``y`` binary | The linking ``y \le x`` |
| ``y \le C (1 - x)`` with ``C \ge 1`` and ``y`` binary | The linking ``y \le \bar x`` with a new leader variable ``\bar x = 1 - x`` (named `x_compl`) |
| Anything else, ``x`` binary | A follower copy `x_copy` of ``x``, which replaces ``x`` in the follower constraints and is fixed to ``x`` by two linking constraints |
| Anything else, ``x`` not binary | Not supported (error) |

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
