# Roadmap

Planned changes:

- **Package structure:** sort the source files into one folder per component
  and move Networks from `examples/HNDP/` into the package.
- **Optional solver dependencies:** load Gurobi and MibS as package extensions,
  so that `using JuBiC` does not need a Gurobi license.
- **More MIP solvers:** solver wrappers for MIP solvers other than Gurobi, see
  [MIP Solver](../core/overview.md#MIP-Solver).
- **BilevelJuMP import:** build a `JuBiCModel` from an existing
  `BilevelJuMP.BilevelModel`.
- **Networks on the Interface:** build the HNDP models with the Interface.
