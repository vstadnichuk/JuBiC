# GBC optimality cuts: constant snapped, ξ not (investigation note)

Status: diagnosis only, no source change. Found while prototyping the Interface (v0.7).

## Summary

In `build_opt_cut` (`src/model_structs/connector_lp.jl`), the constant of a GBC optimality cut and its big-M coefficient ξ are computed from different numbers:

- the constant `s − optL2·g` is passed through `_adjust_optcut_constant` (around line 577). With `integer_obj = false`, this *snaps* it to `optL2_risk` (the follower's leader cost at the incumbent) whenever the two differ by less than 0.1;
- ξ (`_compute_opt_cut_bound_coefficient`, around line 594) is computed from the *raw* values: `ξ = s − optL2·g − lower_bound_obj_contribution`.

If the Pareto refinement returns `s` and `g` slightly off (it may move the connector objective within `pareto_band_tolerance = 1e-4`), the constant is raised by δ while ξ is not. At every leader decision where ξ switches on (a resource used by the incumbent's follower solution is closed), the cut is then δ above its valid value. The cut can exceed the true follower contribution by δ.

Effects:
1. **Without partial decomposition:** the reported objective is inflated by about δ per follower cut, e.g. 1.0001 instead of 1 (getting-started example), or −6.9998 instead of −7 (HNDP toy, two users).
2. **With a partial decomposition linked by an equality** (`subObj == r(y_relaxed)`, as in `build_hndp_gbc_instance`): if at some leader decision the relaxed follower region pins `r` to its lower bound, the cut makes that decision infeasible in the master. The getting-started example then returns objective 10 at x = (1,1) instead of the optimum 1 at x = (1,0).

It does **not** occur with `PARETO_NONE`, or with `integer_obj = true`, which is what the HNDP tests and the HNDP experiment runner use by default (`hndp_experiment_runner.jl`: `integer_obj = true` unless configured).

## Reproduction (getting-started example, expert API)

Problem: `min x1 − x2 + 10 y2` with follower `min −y1 − y2` s.t. `y1 ≤ x1, y2 ≤ x2, y1 = 1`, all binary. Optimum x = (1, 0), objective 1.

```julia
using JuBiC, JuMP, Gurobi

function build(link::Symbol)
    solver = GurobiSolver()
    optimizer = () -> JuBiC.get_next_optimizer(solver)
    A = [1, 2]
    mm = Model(optimizer)
    @variable(mm, x[A], Bin)
    @objective(mm, Min, x[1] - x[2])
    partial = function (m, subObj)          # relaxed follower block, as build_hndp_gbc_instance does
        @variable(m, 0 <= yp[A] <= 1)
        @constraint(m, [a in A], yp[a] <= x[a])
        @constraint(m, yp[1] == 1)
        link == :eq ? @constraint(m, 10 * yp[2] == subObj["Sub0"]) :   # HNDP form
                      @constraint(m, subObj["Sub0"] >= 10 * yp[2])
    end
    master = Master(mm, A, Dict(a => x[a] for a in A), ["Sub0"], partial)
    sub = Model(optimizer)
    @variable(sub, y[1:2], Bin)
    @constraint(sub, y[1] == 1)
    obj = @expression(sub, -y[1] - y[2])
    @objective(sub, Min, obj)
    set_silent(sub)
    return Instance(master, [SubSolverJuMP("Sub0", sub, A, y, 10 * y[2], obj)]), solver
end

for link in (:eq, :geq)
    inst, solver = build(link)
    p = GBCparam(solver, true, mktempdir(), "lp", PARETO_OPTIMALITY_ONLY, 60.0)  # integer_obj = false
    stats = solve_instance!(inst, p)
    println(link, ": ", stats.data["Opt"])
end
```

Observed results (Gurobi 13, Julia 1.11):

| link | Pareto | integer_obj | Opt | x |
|---|---|---|---|---|
| `==` | OPT | false | **10.0** | (1, 1), wrong |
| `>=` | OPT | false | 1.0001 | (1, 0) |
| `==` | None | false | 1.0 | (1, 0) |
| `>=` | None | false | 1.0 | (1, 0) |
| `==` | OPT | true | 1.0 | (1, 0) |
| `==` / `>=` | OPT | false, snapping disabled* | 1.0 | (1, 0) |

\* `_adjust_optcut_constant` overridden in-process to return `constvalue` unchanged.

## Trace of the wrong case (`==`, Pareto on)

From `debuglogGBC.txt` (debug output on):

1. The master proposes x̂ = (1, 1). The follower response is y = (1, 1), `optL2 = c = −2`, `r = 10`; `lower_bound_obj_contribution = 0`.
2. After Pareto refinement, the connector LP returns `s = −9.9999`, `g = 9.9999`, `k = 0`. The exact values would be `s = −10`, `g = 10`.
3. `s − optL2·g = 9.9999` is snapped by `_adjust_optcut_constant` to `optL2_risk = 10`.
4. `ξ = s − optL2·g − 0 = 9.9999` (not adjusted), applied to both resources because y uses both.
5. Cut: `subObj ≥ 10 − 9.9999(1 − x1) − 9.9999(1 − x2)`, logged as `9.9999 x[1] + 9.9999 x[2] − subObj ≤ 9.9998`.
6. At x = (1, 0) the cut requires `subObj ≥ 0.0001`, but the true value is 0. With the equality link, the relaxed block forces `subObj = 10·yp2 = 0` there (yp2 ≤ x2 = 0). So x = (1, 0) becomes infeasible, and GBC ends at x = (1, 1) with objective 10.

## HNDP toy instances (`build_hndp_gbc_instance`)

`examples/HNDP` toy builders, run with `GBCparam(solver, false, dir, "lp", pareto, 60, integer_obj)`:

| instance | true optimum | pd = true (all settings) | pd = false, Pareto on, integer_obj = false | pd = false, other settings |
|---|---|---|---|---|
| two users | −7 | −7 | **−6.9998** | −7 |
| all decision arcs | −7 | −7 | −7 | −7 |
| weighted user | −4 | −4 | **−3.9999** | −4 |

So on these instances the HNDP equality link did not produce a wrong solution (the relaxed flow regions are wide enough to absorb δ). The inflation itself is visible as soon as `integer_obj = false`.

## Where to fix (suggestions, not applied)

- Compute ξ from the *adjusted* constant: `ξ = cut_rhs − lower_bound_obj_contribution` (and use it for `trim_coeff`). Then the cut is still tight at x̂ and drops to the lower bound wherever ξ is active.
- Or only snap the constant if the snapped value is consistent with `s` and `g` (e.g. shift `s` by the same amount before computing ξ).
- Independently, a partial decomposition linked by `subObj ≥ r(y_relaxed)` is the safer formulation; it is a relaxation with the same lower bound. The Interface compiler already uses `≥`.
