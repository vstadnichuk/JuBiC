# JuBiC Interface refactoring proposal (draft, branch `interface`)

Status: proposal plus a first prototype (v0.7). Sections 0–4 are the original proposal. **Section 5 records what the prototype implements and where it deviates from the proposal.** Covers task 1 (Interface syntax) and task 2 (how the code is split into the new blocks).

---

## 0. What the code does today (the facts the design is based on)

- A user builds **solver-specific** objects by hand: `Master` (GBC), `BlCMaster` (BlC, includes the HPR and a `big_m` function), `BlCLagMaster` (HPR plus the second-level objectives), `MIPMaster`, `MibSMaster` (a `BilevelJuMP.BilevelModel`), and one `SubSolver` per follower (`SubSolverJuMP`, `SubSolverBlCJuMP`, `SubSolverMiBS`, `AStarSolver`).
- So **the same bilevel problem is built up to ~9 times**. `examples/HNDP/hndp_model_generation.jl` has `build_hndp_{blc,blclag,gbc,mibs,hybrid_blc,sd,sd_auto,path,hybrid}_instance`, and they mostly repeat the same flow constraints in different wrappers. The Interface should remove exactly this duplication.
- The structure JuBiC needs:
  - leader variables `x`, with a set of **binary linking variables indexed by resources `A`**;
  - followers `f = 1..F`, each with its own JuMP model, its follower objective `c_f(y_f)` (`c_objterm`), and its contribution to the leader objective `r_f(y_f)` (`r_objterm`);
  - **linking** of the form `y_f[a] <= x[a]` (binary, unit capacity; `_create_link_varsC` generates the copies, and capacities are deprecated);
  - leader minimisation, and followers that are independent once `x` is fixed.
- A generic "find the linking pattern" pass already exists for MibS files: `mibs_instance_gbc_preprocess.jl` + `mibs_instance_gbc_builder.jl` (MPS/AUX → GBC instance), and `mibs_transformation.jl` (`transform_GBC_to_MibS`, `merge_subproblems`). These are already **compiler passes between representations**. They belong to the Interface, not to a solver.
- Parameters mix three kinds of things:
  - solver settings (`runtime`, `threads_*`, `pareto`, `warmstart`, `g_round_digit`, …);
  - output/logging settings (`debbug_out`, `output_folder_path`, `file_format_output`);
  - **problem properties** (`integer_obj`; `big_m` sits on the `BlCMaster`/`SubSolverBlCJuMP` models; `partial_decomposition` and `objL2` sit on `Master`).
- Some configuration is passed **through `RunStats`**: `stats.data["enable_output_logs"]` and `stats.data["branching_rule"]`. Results are a `Dict{String,Any}` with keys that differ per solver (`"Opt_status"` vs `"MibSStatus"`).
- Positional constructors with up to 21 arguments, plus several backward-compatible overloads (`GBCparam` has 9 methods).

---

## 1. Interface syntax (task 1)

### 1.1 Design principles

1. **One model, many solvers.** The user builds the bilevel model once. Each solver gets its own internal representation from a *compile* step, and the user model is never mutated. This is also what Benchmark needs.
2. **BilevelJuMP look and feel.** `Upper(m)`, `Lower(m)`, `@variable/@constraint/@objective`, `optimize!`, `value`, `objective_value`, `termination_status`. A plain `BilevelJuMP` model should "just work" when it has JuBiC structure.
3. **Three kinds of configuration, kept apart:**
   - **Model data / model parameters.** Properties of the problem instance that are valid no matter which algorithm runs: big-M values, custom follower oracles (A*), master relaxation hints, integrality of objectives. They are attached to the **model**.
   - **Solver parameters.** How an algorithm runs: time limit, threads, Pareto mode, warm start, tolerances, numerical bounds (`infinity_num`, `connector_s_bound`, `g_round_digit`). They are attached to the **solver object**.
   - **Run/output options.** Output folder, export format, debug logs, seed. They are shared by all solvers, so they go in one `OutputOptions`/`RunOptions` struct.
4. **Every solver declares its requirements.** Before compiling, `check(model, solver)` reports what is missing: an **error** if the run is impossible, a **warning plus a documented fallback** if a default exists.

### 1.2 Build on BilevelJuMP or not? Recommendation

| Option | Pros | Cons |
|---|---|---|
| **A. Wrap `BilevelJuMP.BilevelModel`** (JuBiC adds follower tags, linking declarations, model parameters) | Cheapest. Users already know the syntax. BilevelJuMP's own variable-ref machinery lets lower-level variables appear in the upper objective. The MibS route already uses `BilevelModel`. BilevelJuMP's reformulation modes (SOS1, Fortuny-Amat/McCarl, strong duality, …) come almost for free as extra AddOn benchmarks. | BilevelJuMP has **one** lower level, so multiple followers have to be tags on top of it. Depends on BilevelJuMP internals (pinned to 0.6.2). Maintenance risk upstream. |
| B. Own JuMP extension that mirrors the syntax (`JuBiCModel <: JuMP.AbstractModel` with its own variable refs) | Full control. Native multi-follower. No dependency on upstream internals. | Reimplements a few thousand lines of BilevelJuMP (mixed-level expressions, name handling, printing). |

**Recommendation: A now, built so that it can be swapped for B later.** Put an internal intermediate representation (IR) between the frontend and the solvers:

```
user syntax (BilevelJuMP + JuBiC tags) ──frontend──▶ JuBiC IR (DecomposedBilevel) ──compile(solver)──▶ Core / AddOn objects
MibS MPS+AUX files ─────────────────────reader────▶       ▲
Networks problem data ──────────────────builder───────────┘
```

Solvers only see the IR, never BilevelJuMP. If BilevelJuMP becomes a burden, only the frontend changes.

The IR (sketch):

```julia
struct FollowerIR
    name::String
    model::JuMP.Model             # follower-only JuMP model (y_f and its constraints)
    y_link::Dict{Any,VariableRef} # resource a => y_f[a]
    c_obj::AffExpr                # follower objective (Min)
    r_obj::AffExpr                # follower's contribution to the leader objective
    oracle::Union{Nothing,Any}    # optional custom oracle (A*, …)
end

struct DecomposedBilevel
    leader::JuMP.Model            # leader-only model, Min sense
    A::Vector                     # resources
    x_link::Dict{Any,VariableRef} # resource a => x[a]
    followers::Vector{FollowerIR}
    params::ModelParameters       # big_m, relaxation hints, integer_obj, …
    var_map                       # user var => IR var (for value() after solve)
end
```

Everything a Core/AddOn solver needs can be derived from this:
- the GBC `Master` (leader plus, optionally, the LP relaxation of the follower blocks as "partial decomposition");
- the HPR for BlC/BlCLag (leader plus all follower blocks);
- the merged single-follower `BilevelModel` for MibS (what `merge_subproblems` does today);
- the strong-duality MIP.

### 1.3 Modeling syntax

```julia
using JuBiC, JuMP, Gurobi

model = BilevelModel()          # JuBiC.BilevelModel: wraps BilevelJuMP.BilevelModel + JuBiC metadata

A = [1, 2]
@variable(Upper(model), x[A], Bin)

# --- multi-follower: name each follower explicitly ---
F = Follower(model, "Sub0")     # works like Lower(model), but tagged
@variable(F, y[1:2], Bin)
@constraint(F, y[1] == 1)
@objective(F, Min, -y[1] - y[2])

# Linking: declares the resource set and the y <= x pattern JuBiC relies on
@linking(F, [a in A], y[a] <= x[a])

# Leader objective may contain follower variables; the frontend splits it
# into leader-only terms (master) and r_f terms per follower.
@objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
```

Multi-follower is a loop:

```julia
for u in users
    F = Follower(model, u.name)
    @variable(F, flow[arcs], Bin)
    @constraint(F, flow_conservation(u, flow))
    @objective(F, Min, sum(u.cost[a] * flow[a] for a in arcs))
    @linking(F, [a in decision_arcs], flow[a] <= x[a])
    add_to_upper_objective!(model, sum(u.risk[a] * flow[a] for a in arcs))
end
```

Decisions behind this syntax:

- **`Lower(model)` stays valid** and means one follower named `"default"`. A pure BilevelJuMP model therefore needs no changes. With `followers = :auto` the frontend can also **detect independent followers** as connected components of the lower-level constraint/variable graph. A block-separable lower level is mathematically the same as independent followers.
- **Linking is explicit (`@linking`) and is also auto-detected for validation.** Only explicit declarations fix the resource keys `a`, which become cut indices, labels in the logs and keys in `big_m(a, f)`. Auto-detection reuses the `_is_var_in_lower_model_without_linking` logic from the MibS preprocessing. If the user omits `@linking`, it is inferred, with an `@info` saying what was found. If the pattern isn't there, you get a clear error naming the offending constraint.
- **Optimistic bilevel semantics** are the default, and the docs say so explicitly (as BilevelJuMP does).
- `@objective(Upper(model), Max, …)` and follower `Max` are flipped internally. The Core only sees `Min`.
- **What the frontend rejects (capability check, not a crash deep inside GBC):**
  - upper-level constraints that contain follower variables (coupling constraints);
  - non-binary linking variables;
  - linking that is not `y <= x`;
  - follower constraints that use `x` other than through the linking.

  Each comes with a message saying which solvers *would* accept it (for example MibS accepts coupling constraints).

### 1.4 Model parameters (attached to the model / to a follower)

```julia
# big-M for the Benders-like cuts: a model property, valid for every solver that uses it
set_big_m(model, (a, f) -> M[f][a])          # global
set_big_m(F, a -> 100.0)                     # per follower
set_big_m(F, (a, cost, xvals) -> ...)        # cost-aware callback (today's extended signature)

# Custom follower oracle (replaces solving the follower JuMP model)
set_oracle(F, AStarOracle(structure, cost_structure))

# Master relaxation hint (today: Master.partial_decomposition closure / objL2)
set_master_relaxation(F, :lp)                # copy follower block as LP into the GBC master
set_master_relaxation(F, :none)

# Problem properties
set_property(model, :integer_objective, true) # today GBCparam.integer_obj / BLCparam.integer_obj
```

The rule for deciding which bucket something goes in: **if two different solvers would need the same value and the value depends on the instance, it is a model parameter.** That is why `big_m` (used by BlC, BlC-auto's `SubSolverBlCJuMP`, the strong-duality reformulation and GBC with bilevel followers) and `integer_obj` move to the model.

### 1.5 Choosing a solver and its parameters

Solver objects are plain, keyword-constructed values. That makes them easy to store in benchmark grids and easy to print or serialise:

```julia
gbc  = GBC(mip = Gurobi.Optimizer; time_limit = 600, pareto = :optimality,
           warmstart = true, threads = 8, follower = :mip)
blc  = BlC(mip = Gurobi.Optimizer; big_m = :auto)        # :auto | :user | :auto_if_missing (default)
mibs = MibS(time_limit = 600)                             # AddOn
sd   = StrongDuality(mip = Gurobi.Optimizer; product = :indicator)   # AddOn reformulation
out  = OutputOptions(dir = "runs/x", format = "lp", debug = false, logs = false, seed = 42)

set_solver(model, gbc)        # mirrors BilevelJuMP's BilevelModel(optimizer; mode = …)
optimize!(model)              # or: optimize!(model, gbc; output = out)

termination_status(model)     # MOI status, the same for every solver
objective_value(model)
value.(x); value(y[2])        # mapped back through the IR to the user's variables
solve_time(model)
solver_statistics(model)      # the RunStats (normalised keys) for experts
```

`BlC` with automatic big-M and `BlC` with user big-M are **one solver with a mode**, as you suggested. `BlCLag` becomes an internal name, kept as a deprecated alias.

### 1.6 Requirements, checks and warnings

Each solver implements:

```julia
requirements(::BlC)  -> [Requires(:big_m; when = s -> s.big_m == :user, fallback = :auto)]
supports(::MibS, features) -> features.n_followers == 1 || :merge   # can merge followers
check(model, solver) -> CheckReport   # called by optimize!, also callable alone
```

What the user sees:

```text
julia> optimize!(model, BlC(big_m = :user))
┌ Warning: BlC(big_m = :user) needs the model parameter `big_m`, but it is not set for followers "u3", "u7".
│ Falling back to automatic big-M generation (Lagrangian) for this run.
│ Set it with `set_big_m(F, …)`, or use `BlC(big_m = :auto)` to silence this warning.

julia> optimize!(model, GBC(follower = :bilevel_mip))
ERROR: GBC(follower = :bilevel_mip) uses SubSolverBlCJuMP, which needs `big_m` for its internal no-good cuts,
and there is no automatic fallback. Set `set_big_m(...)` or use `follower = :mip` / `follower = :mibs`.
```

Important nuance found in the code: **`BlC(big_m = :auto)` (today BlCLag) is only truly big-M-free with the MibS follower oracle.** With `SubSolverBlCJuMP` the follower oracle itself still takes a `big_m` (see `test/bilevel_subsolver.jl`, `a -> 100.0`). The requirement table has to reflect this, otherwise "automatic big-M" promises too much.

### 1.7 Interface helpers for experiments (thin)

```julia
results = compare(model, ["GBC" => gbc, "BlC" => blc, "MibS" => mibs]; output = out)  # Vector of result rows
```

That is all the Interface does for experiments. Grids over instances, resume, CSV snapshots, JSON configs and plots belong to Benchmark (see 2.3).

---

## 2. Splitting the code into the new blocks (task 2)

### 2.1 Dependency direction

```
Networks ─┐
          ├─▶ Interface ─▶ AddOn ─▶ Core
Benchmark ┘        └──────────────▶ Core
```

- **AddOn → Core** cannot be avoided: `SubSolverMiBS` implements Core's `SubSolver` API and is used *inside* BlC. AddOn solvers also share `RunStats`, `SolverWrapper` and logging. So the shared infrastructure goes in a `Core.Base` submodule rather than a sixth block.
- **Benchmark builds on Interface, not the other way round.** An experiment is "(model factory) × (solver object) × (output options)". Solver objects come from the Interface. The JSON config → solver mapping (today `_infer_solver_name`/`_build_solver_params` in `batch_solve.jl`) becomes a **solver registry in the Interface** (`solver_from_config(::Dict)`), and Benchmark only iterates, runs, collects and writes. If Interface depended on Benchmark, the core user API would pull in CSV/DataFrames/plotting.
- **Networks uses the Interface for models** (one `build_model(hndp)` replaces the 9 builders). It only reaches into Core to *implement* the A* oracle, and it registers its own solver `PathMIP(hndp)` through the Interface extension point (`AbstractJuBiCSolver`: `requirements`, `compile`, `run`).

### 2.2 File-by-file mapping

| Today | New block | Notes |
|---|---|---|
| `solvers/solver_statistics.jl`, `solvers/solver_wrapper.jl`, `Auxilliaries.jl`, `utils/logging_utils.jl`, abstract `SolverParam`, exceptions in `model_structs/sub_solver.jl`, status labels | **Core.Base** | Shared kernel. Move the Gurobi-specific internals (`_flush_model_updates!`, `BranchPriority`) into a Gurobi package extension. |
| `model_structs/master.jl`, `blc_master.jl`, `blc_lag_master.jl`, `instance.jl`, `sub_solver.jl` (SubSolver API) | **Core** | Stays the low-level "expert API", which the Interface compiles to. |
| `model_structs/connector_lp.jl`, `connector_lp_blc.jl` | **Core** | |
| `solvers/gbc_solver.jl`, `blc_solver.jl`, `blclag_solver.jl` | **Core** | BlC and BlCLag become one public `BlC` with a big-M mode. |
| GBC/BLC/BlCLag parts of `solver_parameters.jl` | **Core** (internal) + **Interface** (public kwargs) | Core keeps its structs internally. The public `GBC(...)`/`BlC(...)` objects are `@kwdef` and get rid of the positional overloads. |
| `sub_solvers/sub_solver_mip.jl`, `sub_solver_blc_mip.jl` | **Core** (oracles) | |
| `sub_solvers/a_star_search.jl`, `labeling.jl` | **Core** (oracles) | Generic A*/labeling framework. Problem labels live in Networks. |
| `solvers/solvers.jl` (`solve_instance!` dispatch) | **Core** | Kept as the low-level entry point. The Interface's `optimize!` calls it. |
| `utils/gbc_instance_io.jl` | **Core** | Or Interface, if the format becomes "write the IR". |
| `solvers/mibs_solver.jl`, `model_structs/mibs_master.jl`, `sub_solvers/sub_solver_mibs.jl` | **AddOn.MibS** | `SubSolverMiBS` is an AddOn oracle that plugs into Core. |
| `mibs_parser/mibs_instance_to_file_input.jl`, `mibs_mps_reader.jl`, `mibs_aux_reader.jl`, `mibs_input_reader.jl` | **AddOn.MibS** (file IO) | |
| `mibs_parser/mibs_instance_gbc_preprocess.jl`, `mibs_instance_gbc_builder.jl`, `mibs_instance_builder.jl`, `mibs_transformation.jl` | **Interface** (frontend/compiler passes) | Linking detection, MPS/AUX → IR, IR → merged single follower. |
| `solvers/mip_solver.jl`, `model_structs/mip_master.jl` | **AddOn.MIP** | "Solve a compact model with JuBiC stats." |
| `solvers/strong_duality_wrapper.jl` | **AddOn.Reformulations** | Becomes `StrongDuality(...)`. Add BilevelJuMP's own modes here too. |
| `solvers/batch_solve.jl` | **Benchmark** (runner, CSV, snapshots, resume) + **Interface** (`solver_from_config` registry) | |
| `print_stats_to_csv`, `stats_to_dataframe`, `collect_all_keys` | **Benchmark** | |
| `examples/HNDP/hndp_instances.jl`, `hndp_network_generation.jl`, `hndp_multimodal_generation.jl`, `examples/data/*` | **Networks** | |
| `examples/HNDP/hndp_model_generation.jl` | **Networks**, rewritten | Generic part → one `build_model(hndp)` using the Interface. Path-based models (`build_hndp_path_instance*`), big-M derivation (`_derive_user_big_m_values`) and hybrid builders stay in Networks as `PathMIP`/`Hybrid` solvers and `hndp_big_m(...)` model-parameter providers. |
| `examples/HNDP/hndp_astar_wrapper.jl` | **Networks** | Implements Core's A* oracle for HNDP. |
| `hndp_experiment_runner.jl`, `run_hndp_manifest.jl`, `run_multimodal_sweep.jl`, `hndp_benchmark_calibration.jl` | **Networks** (experiment scripts) on **Benchmark** | |
| `hndp_benchmark_plots.jl` | **Benchmark** (generic plots) + Networks (HNDP-specific labels) | |
| `hndp_cut_postprocess.jl` | **Networks** | Relies on HNDP variable names and regexes. |
| *(new)* `BilevelModel`, `Follower`, `@linking`, `set_big_m`, `set_oracle`, solver objects, `check`, result queries, `compare`, solver registry | **Interface** | |

### 2.3 Packaging (suggested phases)

1. **Phase 1 – submodules, one package.** `src/Core/`, `src/AddOns/`, `src/Interface/`, plus `JuBiC.Benchmark` and `JuBiC.Networks` as submodules (Networks moved out of `examples/`). Enforce the dependency direction by only `using` downward. Tests stay green the whole time.
2. **Phase 2 – split heavy dependencies.** `lib/JuBiCBenchmark` (CSV, DataFrames, plotting) and `lib/JuBiCNetworks` (Graphs, OSM/JSON) as separate packages in the same repo. Gurobi and MibS_jll become **package extensions** (weak dependencies), so `using JuBiC` doesn't require a Gurobi licence.

---

## 3. Things that need your attention / decisions

1. **Shared kernel** (`RunStats`, `SolverWrapper`, logging, status labels, exceptions) is not on your list. Proposal: it lives in `Core.Base`, and AddOn depends on Core.
2. **Result/solution API.** Today you get `RunStats` with solver-specific string keys (`"Opt_status"` vs `"MibSStatus"`) and no `value(x)` for the user's variables. The Interface needs normalised keys and a variable map back through the compile step (including the MibS file round trip).
3. **Configuration hidden in `RunStats`** (`enable_output_logs`, `branching_rule`) has to move into `OutputOptions` and the solver parameters.
4. **Structural limits must be explicit in the frontend:** binary `y <= x` linking with unit capacity, no coupling constraints, followers independent given `x`, optimistic semantics. Decide whether the Interface should *reformulate* (for example add binary indicators for continuous `y`, or support `y <= C*x`) or *reject*. I suggest rejecting first, with clear messages.
5. **"Automatic big-M" with `SubSolverBlCJuMP` still needs a big-M** for the follower oracle (see 1.6). Decide whether BlC(auto) should default to the MibS oracle or require big-M for the follower.
6. **Partial decomposition** is a user closure today. With the IR it can be automatic (copy the follower block as an LP into the master), which `set_master_relaxation` can override.
7. **Optimizer and environment handling.** `GurobiSolver` manages environments for parallel workers. The Interface takes JuMP-style optimizer constructors (`mip = Gurobi.Optimizer`) and maps them to a `SolverWrapper`. Non-Gurobi solvers need a generic wrapper (no branch priorities, no `_update_if_necessary`).
8. **Backward compatibility.** Keep `Instance`/`Master`/`solve_instance!` exported as the expert API for one release (0.7) with deprecation notes. Regression safety net: the HNDP toy tests with known optima (`TOY_*_OPT`) run both through the old builders and through `Networks.build_model` + Interface, and the objectives must match.
9. **Dependency hygiene.** `Documenter`, `Test` and `BenchmarkTools` are in `[deps]` and should go to the docs/test environments. Generated `logs/` and `tmp/` content is present in the working tree. Check that it is gitignored.
10. **Naming cleanup while things move anyway:** `debbug_out` → `debug`, `BLCparam`/`BlCLagparam` → one `BlC`, and `Auxilliaries.jl`.
11. **Docs** need a new top-level "Modeling with the Interface" page. The current `getting_started.md` example becomes the expert-API page.

---

## 4. Suggested first implementation steps

1. Write the IR (`DecomposedBilevel`) and a compiler `IR → (Master, [SubSolverJuMP])` for GBC. Test it on the `getting_started` example.
2. Frontend from `BilevelJuMP.BilevelModel` with a single `Lower` → IR (linking auto-detection). Check how robust BilevelJuMP 0.6.2's internals are for this: upper/lower JuMP models and the variable link maps.
3. Add `Follower(model, name)` and `@linking`. Then compile the IR for BlC (HPR), MibS (merged) and StrongDuality.
4. Requirements/check system, `OutputOptions`, normalised results.
5. Rewrite the HNDP builder as `Networks.build_model` and run the regression tests against the old builders.
6. Move files into the block structure (mostly mechanical once steps 1–5 work).

---

## 5. Prototype status (v0.7, branch `interface`)

### 5.1 Decisions taken (after review)

- **Partial decomposition is a solver parameter:** `GBC(partial_decomposition = true)` (default). The compiler copies each follower's LP relaxation into the master. It is no longer a model property or a user closure.
- **Custom subsolvers** are one function `solve(q::FollowerQuery) -> FollowerResponse` (Core: `SubSolverOracle`). It solves `min α·c(y) + β·r(y) + Σ k_a y_a` over the follower's feasible set with forbidden resources removed (α, β, k ≥ 0). That is enough for `solve_sub_for_x`, the lower bound on the leader contribution, and GBC's `separation!`.
  **Bilevel case:** `separation_BlC!` needs follower solutions that are *bilevel feasible*. This is a separate user function, `set_bilevel_subsolver(F, f)`, with the same `FollowerQuery`/`FollowerResponse` types. It chooses resources to block and returns the follower's optimal response to the rest (`FollowerResponse(; blocked = ...)`); the user guarantees bilevel feasibility. BlC with automatic big-M and `GBC(big_m_with_lc = true)` require it for every follower (or, for BlC, an explicitly chosen built-in bilevel subsolver), otherwise termination status `INVALID_MODEL`.
- **No PathMIP in the Interface.** The Interface first offered `CompactMIP` (AddOn MIP wrapper for single-level JuMP models); it was replaced by `StrongDuality`, the generic strong-duality reformulation of a `JuBiCModel`. Networks builds path models itself and solves them with the Core MIP wrapper.
- **Statuses are MathOptInterface termination statuses.** `src/solvers/solver_status.jl` (Core) maps the historical status strings directly to `MOI.TerminationStatusCode` (`termination_status(stats)`). An earlier separate `SolveStatus` enum was removed because it mapped almost one-to-one to MOI codes.
- **The user writes the model and picks a solver (default `GBC`).** `check_compatibility(model, solver)` returns a `CompatibilityReport` with `COMPATIBLE` / `COMPATIBLE_WITH_WARNINGS` / `INCOMPATIBLE`, the issues and the decisions taken. `optimize!` never throws for structural problems. It returns termination status `INVALID_MODEL`.
- **Version 0.7.0** in `Project.toml`.
- **Unit tests are their own block** (`test/`), grouped by block: `core`, `addon`, `interface`, `benchmark`, `integration`, `networks` (HNDP; opt-in), plus shared `testutils.jl` and `fixtures/`.

### 5.2 Deviation from the proposal: no BilevelJuMP wrapper

The proposal recommended wrapping `BilevelJuMP.BilevelModel`. While prototyping, a simpler route turned out to fit JuBiC better:

- `JuBiCModel` holds **one plain JuMP model for the leader and one per follower**. `Upper(model)` and `Follower(model, name)` are thin views (`<: JuMP.AbstractModel`) that forward `@variable`, `@constraint`, `@objective` and `@expression` to these models.
- So the result of modeling *is* the decomposed structure (the IR of section 1.2). There is no need to take a BilevelJuMP model apart, and there is no dependency on BilevelJuMP internals.
- `Upper` and `Lower` *extend BilevelJuMP's own functions*, so `using BilevelJuMP, JuBiC` gives no name clashes. The syntax stays identical.
- Cross-level references are handled where they occur:
  - the leader objective is split by variable owner into the leader part and the `r_f` terms;
  - a follower constraint of the form `y <= x` is recognised as linking;
  - every other cross-level constraint is recorded as a structural issue.
- An importer `from_bileveljump(::BilevelModel)` (with automatic follower detection) is still worth adding later for users with existing BilevelJuMP models. The MibS parser's linking detection can be reused for it.

### 5.3 What is implemented

| File | Block | Content |
|---|---|---|
| `src/solvers/solver_status.jl` | Core | `status_from_label`, `termination_status(stats)`, `has_solution` |
| `src/solvers/sub_solvers/sub_solver_oracle.jl` | Core | `SubSolverOracle`, `FollowerQuery`, `FollowerResponse`, `infeasible_response` |
| `src/interface/model.jl` | Interface | `JuBiCModel`, views, `@linking`/`add_linking!`, structural issue recording, `set_big_m`, `set_subsolver` |
| `src/interface/model.jl` | Interface | `JuBiCModel`, views, `@linking`/`add_linking!`, structural issue recording, `set_big_m`, `set_subsolver`, `set_bilevel_subsolver` |
| `src/interface/compatibility.jl` | Interface | `check_compatibility` per solver |
| `src/interface/compile.jl` | Interface | compile to `Master`+`SubSolverJuMP`/`SubSolverOracle` (GBC), HPR+`BlCMaster` (BlC user big-M), HPR+`BlCLagMaster`+`SubSolverBlCJuMP`/`SubSolverMiBS` (BlC automatic big-M), `transform_GBC_to_MibS` (MibS) |
| `src/interface/optimize.jl` | Interface | `optimize!`, `JuBiCResult`, `termination_status`, `objective_value`, `value` (leader values from the solver, follower values as the optimistic response) |
| `docs/src/interface/` | Docs | Interface section of the restructured documentation |

Files have not been moved into block folders yet (step 6 of section 4). `src/interface/` is the first one.

### 5.4 Findings while prototyping

1. **GBC cut constant vs. ξ mismatch (see `gbc_cut_constant_note.md`).** With Pareto refinement and `integer_obj = false`, `build_opt_cut` snaps the cut constant to the incumbent's leader cost but computes the big-M coefficient ξ from the unsnapped connector values. The cut can then be about 1e-4 too strong where ξ is active. Without partial decomposition, this inflates the objective slightly (1.0001 instead of 1; −6.9998 instead of −7 on an HNDP toy). With an equality-linked partial decomposition it can make the optimal leader decision infeasible (getting-started example: 10 instead of 1). On the HNDP toy instances, the equality link did not lead to a wrong solution. The Interface links the relaxation with `subObj ≥ r(y_relaxed)`.
2. **BlC "automatic big-M" with `SubSolverBlCJuMP` still needs big-M values** for the follower's no-good cuts. Automatic big-M therefore requires a bilevel subsolver per follower: a custom one (`set_bilevel_subsolver`), or an explicitly chosen built-in one (`BlC(follower = :jump)` with big-M values, or `:mibs`). Otherwise the termination status is `INVALID_MODEL`.
3. **BlC cuts loop over the master's resource set.** Followers linked to only some resources are padded when compiling: dummy binary linking variables fixed to 0 for JuMP followers, and wrappers that restrict queries to the follower's own resources for custom subsolvers and big-M callbacks. Fixed along the way: BlCLag cached only the cuts that were violated when it first saw a master solution, so a later visit of the same `x` with different `subObj` values was accepted without a cut (wrong objective 4 instead of 7 on the restricted facility example). It now caches all cuts with their values.
4. **MibS ignores objective constants.** The MibS compile step adds them back via an offset (not yet verified against a working MibS, see 5.5).

### 5.5 Not done / open

- MibS: a custom MSVC build of `mibs.exe`, set via a `MibS_jll` preference, hung in the development environment. With the preference removed, the binary bundled with `MibS_jll` works and all MibS tests pass (`JUBIC_TEST_MIBS=auto|0|1` still skips them where MibS does not run).
- Bilevel subsolvers that need to verify bilevel feasibility themselves cannot be checked by JuBiC (the user guarantees it).
- Reading MibS MPS/AUX files into a `JuBiCModel`; a BilevelJuMP importer.
- Moving files into the block structure; Benchmark on top of the solver registry; rewriting the HNDP builders with the Interface (`Networks.build_model`).