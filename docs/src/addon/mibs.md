# Direct `MiBS` Wrapper

JuBiC contains a direct wrapper for the external
[`MiBS`](https://github.com/coin-or/MibS) solver.

## Required Instance Shape

`solve_instance!(inst, params::MibSparam)` expects:

- `inst.master isa MibSMaster`
- `inst.subproblems == nothing`

`MibSMaster` stores a
[`BilevelJuMP.BilevelModel`](https://joaquimg.github.io/BilevelJuMP.jl/stable/).
JuBiC uses the BilevelJuMP-based interface to pass the model to MiBS, so this
wrapper operates on a bilevel model directly rather than on a decomposed
master/subsolver representation.

## Solver Parameters

`MiBS` is configured with `MibSparam`. The most relevant inputs are:

- `debbug_out`: whether instance-level debug artifacts should be written.
- `output_folder_path`: output directory used when output logs are enabled.
- `runtime`: requested runtime limit in seconds.

## Minimal Working Example

The following example builds the facility problem of
[Getting Started](../interface/getting_started.md) directly as a
`BilevelJuMP.BilevelModel` and solves it through the direct MiBS wrapper. MiBS
supports a single lower level, so both customers are modeled in one lower
level, which minimizes the sum of their objectives. The optimum opens
facilities 2 and 3, with objective value 7.

```julia
using JuBiC
using BilevelJuMP

A  = [1, 2, 3]
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2

model = BilevelModel()
@variable(Upper(model), x[A], Bin)
@variable(Lower(model), y1[A], Bin)
@variable(Lower(model), y2[A], Bin)
@constraint(Upper(model), sum(x[a] for a in A) >= 2)

@constraints(Lower(model), begin
    sum(y1[a] for a in A) == 1
    sum(y2[a] for a in A) == 1
    [a in A], y1[a] <= x[a]
    [a in A], y2[a] <= x[a]
end)

@objective(Upper(model), Min, sum(d[a] * x[a] + r[a] * (y1[a] + y2[a]) for a in A))
@objective(Lower(model), Min, sum(c1[a] * y1[a] + c2[a] * y2[a] for a in A))

instance = Instance(MibSMaster(model), nothing)
params = MibSparam(false, mktempdir(), 60.0)

stats = solve_instance!(instance, params)
println(stats.data["Opt"])    # 7
```
