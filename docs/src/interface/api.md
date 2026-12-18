# Interface API Reference

```@meta
CurrentModule = JuBiC
```

## Models and levels

```@docs
JuBiCModel
Upper(::JuBiCModel)
Lower(::JuBiCModel)
Follower
followers
```

## Linking

```@docs
@linking
add_linking!
add_linking_constraint!
@coupling
add_coupling_constraint!
```

## Model parameters

```@docs
set_big_m
set_subsolver
set_bilevel_subsolver
set_follower_bound
```

## Solvers

```@docs
AbstractJuBiCSolver
GBC
BlC
MibS
StrongDuality
BVH
OutputOptions
set_solver
selected_solver
solver_from_config
register_solver!
```

## Compatibility

```@docs
check_compatibility
CompatibilityReport
CompatibilityStatus
CompatibilityIssue
```

## Solving and results

```@docs
JuMP.optimize!(::JuBiCModel)
JuMP.value(::JuBiCModel, ::JuMP.VariableRef)
JuMP.termination_status(::JuBiCModel)
JuMP.has_values(::JuBiCModel)
JuBiCResult
compatibility_report
solver_statistics
```

## Input and output

```@docs
read_bobilib
write_bobilib
JuMP.variable_by_name(::JuBiCModel, ::AbstractString)
```

## Conversion to BilevelJuMP

```@docs
to_bileveljump
BilevelJuMPMap
linking_constraint
```

## Batch experiments

```@docs
run_experiments
```

## Status from run statistics

```@docs
JuMP.termination_status(::JuBiC.RunStats)
```

## Custom subsolvers

```@docs
FollowerQuery
FollowerResponse
infeasible_response
SubSolverOracle
```
