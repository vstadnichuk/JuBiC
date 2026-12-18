# JuBiC Core

JuBiC Core contains the decomposition algorithms developed within JuBiC, and
the infrastructure shared by all solvers:

- **Solvers.** [Generalized Benders cuts (GBC)](gbc.md) and
  [Benders-like cuts (BlC)](blc.md), the latter with user-provided big-M values
  or with [automatically generated coefficients](blc_lag.md) (BlCLag). The
  Interface treats both BlC variants as one solver `BlC` with a big-M mode.
  [BVH](bvh.md), the Benders subproblem decomposition of Byeon and Van
  Hentenryck, for LP followers.
- **Model objects.** `Instance`, the master wrappers, and the
  [subsolver interface](subsolvers.md) with the built-in follower subsolvers
  ([`SubSolverJuMP`](subsolver_jump.md),
  [`SubSolverBlCJuMP`](subsolver_blc_jump.md), [A*/labeling](astar.md)) and the
  custom-function subsolver `SubSolverOracle`.
- **Shared infrastructure.** Solver parameters, MIP solver wrappers
  (`SolverWrapper`, `GurobiSolver`), run statistics (`RunStats`), the
  the mapping of solver statuses to MathOptInterface termination statuses, logging, and numerical safeguards.

Most users reach the Core through the [Interface](../interface/getting_started.md),
which compiles a `JuBiCModel` into Core objects. The pages in this section
describe these objects and algorithms in detail, and show how to use them
directly through the **expert API**:

- [Core overview](overview.md): instances, masters, subsolvers, and parameters.
- [Expert API example](expert_api.md): the toy problem built by hand.
- Solver pages: [GBC](gbc.md), [BlC](blc.md), [BlCLag](blc_lag.md), [BVH](bvh.md).
- Subsolvers: [interface](subsolvers.md), [SubSolverJuMP](subsolver_jump.md),
  [SubSolverBlCJuMP](subsolver_blc_jump.md), [A*](astar.md).
- [Custom (sub)solvers](extending.md): implementing your own.
- [Numerics and status codes](numerics_and_status.md).
- [API reference](api.md).