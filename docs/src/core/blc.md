# Benders-like Cuts (`BlC`)

`BlC` is JuBiC's basic implementation of Benders-like decomposition where the
user provides the big-M coefficients used in the Benders-like cuts. The method
follows the Benders-like cuts approach of Israeli and Wood.

## Mathematical Structure

`BlC` starts from the high-point relaxation (HPR) of the full bilevel problem.
The HPR contains the upper-level constraints together with the feasibility
constraints of all follower problems, while follower optimality is enforced
later through lazy cuts. For JuBiC's multi-follower setting, the HPR therefore
contains the first-level variables `x` and copied follower variables `\hat y^k`
for all followers `k`.

The relaxation has the structure

```math
\begin{aligned}
\min_{x,\hat y}\quad
    & F(x) + \sum_{k \in \mathcal{K}} r_k(\hat y^k) \\
\text{s.t.}\quad
    & x \in X, \\
    & \hat y^k \in Y_k, && k \in \mathcal{K}, \\
    & \hat y^k_a \le x_a, && a \in A,\; k \in \mathcal{K}.
\end{aligned}
```

The HPR is one relaxation of the full bilevel model; it is not a separate
relaxation per follower. It omits the conditions that the copied follower
solutions `\hat y^k` are optimal for their follower objectives. `BlC` restores
these conditions lazily by approximating the follower value functions with
linear constraints.

For an incumbent first-level solution `\bar x`, JuBiC solves the corresponding
follower problem and obtains a follower optimum `\bar y^k`. If the HPR solution
violates follower optimality, `BlC` adds a cut of the form

```math
f_k(\hat y^k)
\le
f_k(\bar y^k) + \sum_{a \in A} M_{ka} \bar y^k_a (1 - x_a).
```

The user must provide valid coefficients `M_{ka}`.

## JuBiC Object Structure

`solve_instance!(inst, params::BLCparam)` expects:

- `inst.master isa BlCMaster`
- `inst.subproblems` to be a collection of compatible follower subsolvers

The master model passed to `BlCMaster` is the HPR model. The nontrivial input is
the big-M callback:

```julia
big_m(a, sub_name)
```

This function must return the big-M coefficient for resource `a` and follower
`sub_name`. JuBiC calls it while generating BlC cuts. The callback must be
defined for every `a in A` and every name in `sub_names`.

## Compatible Subsolvers

`BlC` uses follower subsolvers to evaluate follower optima at incumbent
first-level solutions. The currently implemented supported subsolvers are:

- `SubSolverJuMP`
- `SubSolverMiBS`
- `AStarSolver`

## Solver Parameters

`BlC` is configured with `BLCparam`. The most relevant inputs are:

- `solver`: the MIP solver wrapper used for the HPR master and follower subsolvers.
- `debbug_out`: whether instance-level debug artifacts should be written.
- `output_folder_path`: output directory used when output logs are enabled.
- `file_format_output`: file format used for exported JuMP models, for example `"lp"` or `"mps"`.
- `runtime`: runtime limit in seconds.
- `parallel_separation`: whether follower separations are solved in parallel for one incumbent master solution.
- `threads_master` and `threads_sub_con`: thread limits for the master MIP and subproblem-side work.

The big-M coefficients are not part of `BLCparam`; they are passed through the
callback stored in `BlCMaster`. The legacy `big_m(a, sub_name)` signature remains
supported. Cost-aware callbacks may additionally accept the current follower
objective and current leader solution; see `BlCMaster` in the API reference.

## Minimal Working Example

The example solves the facility problem of
[Getting Started](../interface/getting_started.md): a leader opens at least
two of three facilities, and two customers each choose one open facility
according to their own preferences. The optimum opens facilities 2 and 3, with
objective value 7.

```math
\begin{aligned}
\min_{x,\,y^1,\,y^2}\quad & \sum_{a \in A} d_a x_a + \sum_{f=1}^{2} \sum_{a \in A} r_a y^f_a \\
\text{s.t.}\quad & \sum_{a \in A} x_a \ge 2, \qquad x \in \{0,1\}^A, \\
& y^f \in \underset{\bar y \in \{0,1\}^A}{\arg\min} \Big\{ \sum_{a \in A} c^f_a \bar y_a \;:\;
  \sum_{a \in A} \bar y_a = 1,\; \bar y_a \le x_a \quad a \in A \Big\}
  \qquad f = 1, 2.
\end{aligned}
```

In the `BlC` interface, the master model is the high-point relaxation.

```julia
using JuBiC
using JuMP

A  = [1, 2, 3]
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2

# the follower problem of one customer
function customer(name, c, optimizer)
    sub_model = Model(optimizer)
    set_silent(sub_model)
    @variable(sub_model, y[A], Bin)
    @constraint(sub_model, sum(y[a] for a in A) == 1)
    follower_obj = @expression(sub_model, sum(c[a] * y[a] for a in A))
    @objective(sub_model, Min, follower_obj)
    master_obj_term = @expression(sub_model, sum(r[a] * y[a] for a in A))
    return SubSolverJuMP(name, sub_model, A, y, master_obj_term, follower_obj)
end

function build_blc_example()
    solver = GurobiSolver()
    optimizer = () -> get_next_optimizer(solver)

    hpr = Model(optimizer)
    @variable(hpr, x[A], Bin)
    @variable(hpr, y1[A], Bin)
    @variable(hpr, y2[A], Bin)
    @constraint(hpr, sum(x[a] for a in A) >= 2)
    @constraint(hpr, sum(y1[a] for a in A) == 1)
    @constraint(hpr, sum(y2[a] for a in A) == 1)
    @constraint(hpr, [a in A], y1[a] <= x[a])
    @constraint(hpr, [a in A], y2[a] <= x[a])
    @objective(hpr, Min, sum(d[a] * x[a] + r[a] * (y1[a] + y2[a]) for a in A))
    second_level_obj = Dict(
        "Customer1" => @expression(hpr, sum(c1[a] * y1[a] for a in A)),
        "Customer2" => @expression(hpr, sum(c2[a] * y2[a] for a in A)),
    )

    master = BlCMaster(
        hpr,
        A,
        Dict(a => x[a] for a in A),
        (a, sub_name) -> 10.0,        # big-M values
        ["Customer1", "Customer2"],
        second_level_obj,
    )

    subs = [customer("Customer1", c1, optimizer), customer("Customer2", c2, optimizer)]
    return Instance(master, subs), solver
end

instance, solver = build_blc_example()
params = BLCparam(
    solver,
    false,
    mktempdir(),
    "lp",
    600.0,
)

stats = solve_instance!(instance, params)
println(stats.data["Opt"])    # 7
```

## Worker and branching controls

`parallel_subsolvers` sets the number of follower workers independently of
`threads_master` and `threads_sub_con`. Each worker has its own follower state;
GBC ConnectorLP solves use one solver thread. Callback entry is serialized while
worker separation can run concurrently. `integer_obj` enables the documented
integral-objective stabilization rules.

For JSON-driven runs, `branching_rule` is `"default"`, `"linking_first"`, or
`"fixed_linking_order"`. The setting is stored in the parameter statistics by
the configuration loader. For direct API use, set
`params.stats.data["branching_rule"]` to the selected string before solving.
See [Numerics and Status Codes](../core/numerics_and_status.md) and the
[HNDP parameter reference](../generated/hndp/formulations.md).
