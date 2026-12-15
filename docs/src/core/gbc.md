# Generalized Benders Cuts (`GBC`)

`GBC` is JuBiC's native generalized Benders decomposition solver. Technical
details of the method are described in
[Stadnichuk and Koster](https://optimization-online.org/?p=28877).

## Mathematical Structure

For a first-level solution `x`, follower `k` solves its own lower-level problem

```math
\min\{ f_k(y) : y \in Y_k,\; y_a \le x_a \ \forall a \in A \}.
```

The contribution of follower `k` to the first-level objective is then evaluated
only over lower-level optimal solutions:

```math
\varphi_k(x) =
\min\{ r_k(y) :
    y \in \arg\min\{ f_k(z) : z \in Y_k(x) \}
\}.
```

The first-level problem solved by `GBC` can therefore be written as

```math
\begin{aligned}
\min_x\quad & F(x) + \sum_{k \in \mathcal{K}} \varphi_k(x) \\
\text{s.t.}\quad & x \in X \subseteq \{0,1\}^{|A|}.
\end{aligned}
```

## Lazy Cut Structure

The core idea of `GBC` is to approximate each unknown value function ``\varphi_k``
from below by linear constraints in the first-level variables. The master
contains one auxiliary variable `subObj[k]` per follower and lazy cuts enforce
increasingly tight lower bounds on these variables.

If the current first-level solution is feasible for follower `k`, `GBC`
generates an optimality cut. These cuts generalize
[Lagrangian cuts](https://doi.org/10.1007/s10107-018-1249-5) to the bilevel
setting and are added as linear constraints of the form

```math
\alpha_k + \sum_{a \in A} \beta_{ka} x_a \le \text{subObj}_k,
```

where the coefficients define a generated linear expression in the first-level
linking variables.

If the current first-level solution is infeasible for a follower, `GBC`
generates a feasibility cut to cut off this master solution. These are
automatically generated
[combinatorial Benders cuts](https://doi.org/10.1007/978-3-540-25960-2_14)
in the first-level variables.
They are added as linear constraints of the form

```math
\sum_{a \in A} \delta_a x_a \ge 1, \qquad \delta_a \in [0, 1],
```

which require the leader to make at least one more resource available to the
follower.

## Connector LP

The cut for follower ``k`` at a binary master solution ``\bar x`` is built from
an optimal point ``(s, k, g)`` of the connector LP. With the follower's optimal
value ``\bar c`` and solution ``\bar p`` at ``\bar x`` and a lower bound
``L_k`` on its contribution, the optimality cut is

```math
\text{subObj}_k \;\ge\; s - \bar c\, g - \sum_{a \in A} k_a x_a
  - \xi \sum_{a \in A_{\bar p}} (1 - x_a), \qquad
\xi = s - \bar c\, g - L_k ,
```

where the ``\xi`` terms are added only for ``g > 0``. With `trim_coeff`, each
``k_a`` is capped at ``\xi``; with `big_m_with_lc`, the ``\xi`` terms come from
a BlC subroutine; with `integer_obj`, the coefficients are rounded up. If the
follower is infeasible at ``\bar x``, a ray with ``s = 1``, ``g = 0`` gives the
feasibility cut ``\sum_a k_a x_a \ge 1`` (coefficients above ``0.9`` set to 1).

The parameter `connector` selects how the point is computed:

- `:dual` (default): the connector LP with row generation;
- `:primal`: its Dantzig-Wolfe primal with column generation;
- `:combinatorial`: closed-form master and greedy cover, without an LP solver.

See [Connector LP](connector/index.md) for the formulation and the three
connectors.

## Master Representation Used by `GBC`

The first level is passed as a JuMP model through `Master`
(`src/model_structs/master.jl`):

```julia
struct Master{T}
    model::JuMP.Model
    A::Vector{T}
    link_vars::Dict{T,VariableRef}
    sub_names::Vector{String}
    partial_decomposition::Union{Function,Nothing}
    objL2::Union{Dict{String,<:Any},Nothing}
end

Master(model, A, link_vars, sub_names)  # partial_decomposition = objL2 = nothing
```

- `model`: the first-level JuMP model with the variables, constraints and the
  objective term ``F(x)``. It must be a minimization problem.
- `A`: the resources, i.e. the index set of the binary linking variables.
- `link_vars`: maps each `a in A` to the linking variable ``x_a`` in `model`.
- `sub_names`: the follower names. Each must match the name of one subsolver.
- `partial_decomposition`: optional function `(m, subObj) -> ...` that `GBC`
  calls after adding the variables `subObj[k]` to the master `m`. Use it to add
  constraints or variables on the follower contributions.
- `objL2`: optional map from follower name to a master expression of its
  follower objective. If given, `GBC` adds BlC-style cuts on it in addition to
  the optimality cuts (see `bigMwithLC` below).

In the facility example, the master is built with the short constructor:

```julia
master = Master(master_model, A, Dict(a => x[a] for a in A), ["Customer1", "Customer2"])
```

## Compatible Subsolvers

`GBC` is decomposition-based, so one
[subsolver](../core/subsolvers.md) is required for each follower. The currently
implemented supported subsolvers are:

- `SubSolverJuMP`
- `SubSolverBlCJuMP`
- `SubSolverMiBS`
- `SubSolverOracle` (custom subsolvers of the Interface)
- `AStarSolver` (feasibility cuts from a bounded connector LP)

## Solver Parameters

`GBC` is configured with `GBCparam`. The most relevant inputs are:

- `solver`: the MIP solver wrapper used for the master problem and auxiliary JuMP models.
- `debbug_out`: whether instance-level debug artifacts should be written.
- `output_folder_path`: output directory used when output logs are enabled.
- `file_format_output`: file format used for exported JuMP models, for example `"lp"` or `"mps"`.
- `pareto`: Pareto-cut mode, for example `PARETO_OPTIMALITY_ONLY`.
- `runtime`: runtime limit in seconds.
- `warmstart`: whether connector state is reused across callback solves.
- `bigMwithLC`: whether BlC-style subroutines are used to strengthen some GBC coefficients.
- `trim_coeff`: whether generated coefficients are trimmed by available bounds.

Additional constructor variants expose seed, thread, and numerical-tolerance
settings; see [Core API Reference](../core/api.md).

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

function build_gbc_example()
    solver = GurobiSolver()
    optimizer = () -> get_next_optimizer(solver)

    master_model = Model(optimizer)
    @variable(master_model, x[A], Bin)
    @constraint(master_model, sum(x[a] for a in A) >= 2)
    @objective(master_model, Min, sum(d[a] * x[a] for a in A))
    master = Master(master_model, A, Dict(a => x[a] for a in A), ["Customer1", "Customer2"])

    subs = [customer("Customer1", c1, optimizer), customer("Customer2", c2, optimizer)]
    return Instance(master, subs), solver
end

instance, solver = build_gbc_example()
params = GBCparam(
    solver,
    false,
    mktempdir(),
    "lp",
    PARETO_OPTIMALITY_ONLY,
)

stats = solve_instance!(instance, params)
println(stats.data["Opt"])    # 7, up to numerical tolerance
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
See [Numerics and Status Codes](../core/numerics_and_status.md).

GBC also accepts the keyword `connector_s_bound` to set the ConnectorLP `s` bound.
