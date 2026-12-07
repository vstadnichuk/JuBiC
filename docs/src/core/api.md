# Core API Reference

This page lists the documented exported objects of JuBiC's Core and AddOn
solvers. Start with the [Core overview](overview.md) and the
[expert API example](expert_api.md). The Interface objects, status types, and
custom subsolver types are documented in the
[Interface API reference](../interface/api.md).

## Solving instances

```@docs
solve_instance!
solve_batch!
```

## Objects, parameters, and utilities

```@autodocs
Modules = [JuBiC]
Private = false
Order = [:type, :function, :constant]
Pages = [
    "solver_parameters.jl", "solver_wrapper.jl", "solver_statistics.jl",
    "master.jl", "blc_master.jl", "blc_lag_master.jl", "mip_master.jl", "mibs_master.jl", "instance.jl",
    "sub_solver.jl", "sub_solver_mip.jl", "sub_solver_blc_mip.jl", "sub_solver_mibs.jl",
    "a_star_search.jl", "labeling.jl", "strong_duality_wrapper.jl", "gbc_instance_io.jl",
    "Auxilliaries.jl", "logging_utils.jl",
]
```