# Package Structure

The root module is `src/JuBiC.jl`; it includes all source files and defines the
exports. The source files are not yet sorted into one folder per component, so
the table maps the folders to the components of the [home page](../index.md).

| Files | Component | Content |
|---|---|---|
| `src/interface/` | Interface | `JuBiCModel` and linking (`model.jl`), solver objects and registry (`solvers.jl`), compatibility checks (`compatibility.jl`), compilation to Core instances (`compile.jl`), `optimize!` and results (`optimize.jl`), BOBILib input and output (`io.jl`), batch experiments (`experiments.jl`) |
| `src/model_structs/` | Core | master wrappers, `Instance`, the abstract `SubSolver`, and the cut-generating LPs of GBC and BlCLag (`connector_lp*.jl`) |
| `src/solvers/gbc_solver.jl`, `blc_solver.jl`, `blclag_solver.jl`, `solvers.jl` | Core | the decomposition solvers and the dispatch of `solve_instance!` |
| `src/solvers/sub_solvers/` | Core, AddOn | built-in follower subsolvers: JuMP, bilevel JuMP, oracle, A*/labeling, and MibS (AddOn) |
| `src/solvers/solver_parameters.jl`, `solver_wrapper.jl`, `solver_statistics.jl`, `solver_status.jl` | Core | parameter structs, MIP solver wrappers, `RunStats`, and the mapping to MathOptInterface statuses |
| `src/solvers/mip_solver.jl`, `mibs_solver.jl`, `strong_duality_wrapper.jl`, `src/mibs_parser/` | AddOn | compact MIP wrapper, MibS wrapper, strong-duality reformulation, and MibS file input and output |
| `src/solvers/batch_solve.jl` | Benchmark | Core batch runner and the summary CSV with backups |
| `src/Auxilliaries.jl`, `src/utils/` | Core | helpers, logging, and GBC instance input and output |
| `examples/HNDP/` | Networks | hazmat network design models, generators, and the benchmark pipeline (not loaded by `using JuBiC`) |
| `test/` | Tests | see [Tests](../tests/index.md) |
