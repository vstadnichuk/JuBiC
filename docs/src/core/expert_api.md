# Expert API: Building Instances by Hand

The [Interface](../interface/getting_started.md) builds the solver-specific
objects for you. This page shows what it generates: the facility problem of
[Getting Started](../interface/getting_started.md) assembled directly from Core
objects (`Master`, `SubSolverJuMP`, `Instance`) and solved with
`solve_instance!`. Use this route when you need full control over the
decomposition, for example a hand-written master relaxation or a subsolver type
the Interface does not offer.

## The Facility Problem by Hand

The example is solved in two ways:

- with JuBiC's generalized Benders decomposition (`GBC`),
- and with the direct `MiBS` wrapper on an explicit bilevel model.

### The Example Problem

A leader opens at least two of three facilities ``A = \{1, 2, 3\}``, and two
customers each choose one open facility according to their own preferences:

| | ``a = 1`` | ``a = 2`` | ``a = 3`` |
|---|---|---|---|
| Opening cost ``d_a`` | 1 | 1 | 1 |
| Service cost ``r_a`` | 5 | 1 | 4 |
| Preference cost ``c^1_a`` of customer 1 | 1 | 2 | 3 |
| Preference cost ``c^2_a`` of customer 2 | 3 | 2 | 1 |

```math
\begin{aligned}
\min_{x,\,y^1,\,y^2}\quad & \sum_{a \in A} d_a x_a + \sum_{f=1}^{2} \sum_{a \in A} r_a y^f_a \\
\text{s.t.}\quad & \sum_{a \in A} x_a \ge 2, \qquad x \in \{0,1\}^A, \\
& y^f \in \underset{\bar y \in \{0,1\}^A}{\arg\min} \Big\{ \sum_{a \in A} c^f_a \bar y_a \;:\;
  \sum_{a \in A} \bar y_a = 1,\; \bar y_a \le x_a \quad a \in A \Big\}
  \qquad f = 1, 2.
\end{aligned}
```

The optimum opens facilities 2 and 3 (``x = (0, 1, 1)``), with objective value 7.

### JuBiC Code

The following code builds the problem from Core objects.

```julia
using JuBiC, JuMP

A  = [1, 2, 3]
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2

function build_facility_instance()
    solver = GurobiSolver()
    optimizer = () -> get_next_optimizer(solver)

    # master: the leader's variables, constraints and objective
    master_model = Model(optimizer)
    @variable(master_model, x[A], Bin)
    @constraint(master_model, sum(x[a] for a in A) >= 2)
    @objective(master_model, Min, sum(d[a] * x[a] for a in A))
    xdict = Dict(a => x[a] for a in A)
    master = Master(master_model, A, xdict, ["Customer1", "Customer2"])

    # one subsolver per customer
    function customer(name, c)
        follower_model = Model(optimizer)
        set_silent(follower_model)
        @variable(follower_model, y[A], Bin)
        @constraint(follower_model, sum(y[a] for a in A) == 1)
        follower_obj = @expression(follower_model, sum(c[a] * y[a] for a in A))
        @objective(follower_model, Min, follower_obj)
        leader_term = @expression(follower_model, sum(r[a] * y[a] for a in A))
        return SubSolverJuMP(name, follower_model, A, y, leader_term, follower_obj)
    end

    subs = [customer("Customer1", c1), customer("Customer2", c2)]
    return Instance(master, subs), solver
end

instance, solver = build_facility_instance()
```

This constructs a JuBiC decomposition instance:

- `master_model` contains the leader's variables, constraints and objective
  terms,
- each `follower_model` contains the problem of one customer,
- `Master(...)` wraps the leader's JuMP model,
- `SubSolverJuMP(...)` wraps a follower's JuMP model, together with the
  follower's part of the leader objective (`leader_term`) and the follower
  objective (`follower_obj`),
- and `Instance(master, subs)` combines them into the object expected by
  `solve_instance!`.

### Structural Modeling Requirements

The following structural requirements should be taken into account when modeling with JuBiC:

- The linking variables must be binary. Here those are the `x[a]` variables in
  the master and the `y[a]` variables passed into the follower wrappers.
- The shared resource set `A` is the common indexing set that connects both
  levels.
- The line

```julia
xdict = Dict(a => x[a] for a in A)
```

defines which leader variables are the linking variables seen by JuBiC.

- The line

```julia
SubSolverJuMP(name, follower_model, A, y, leader_term, follower_obj)
```

defines the follower-side linking variables. They must match the shared
resource set `A`, and `name` must be one of the names passed to `Master`.

### Solving with `GBC`

JuBiC provides multiple solver interfaces. Here, we use the native JuBiC solver
`GBC`.

```julia
gbc_out = JuBiC.repo_local_tempdir("docs", "expert_api"; prefix = "gbc")
gbc_param = GBCparam(
    solver,
    false,
    gbc_out,
    "lp",
    PARETO_OPTIMALITY_ONLY,
    60.0,
)
gbc_param.stats.data["enable_output_logs"] = false

gbc_stats = solve_instance!(instance, gbc_param)

println("GBC status: ", gbc_stats.data["Opt_status"])
println("GBC objective: ", gbc_stats.data["Opt"])
```

The parameter object specifies how JuBiC should run this solver. In this example:

- `solver` selects the optimizer backend,
- `gbc_out` is the output directory,
- `"lp"` is the model export format if output files are enabled,
- `PARETO_OPTIMALITY_ONLY` selects the GBC cut strategy,
- and `60.0` is the runtime limit in seconds.

The output reports that the model solved to optimality and that the objective
value is `7` (up to numerical precision).

```text
GBC status: Optimal
GBC objective: 7.0001
```

### Solving the Same Problem with `MiBS`

We can also solve the problem with `MiBS`, using
[BilevelJuMP](https://joaquimg.github.io/BilevelJuMP.jl/stable/). Both
customers are modeled in one lower level:

```julia
using BilevelJuMP

mibs_model = BilevelModel()
@variable(Upper(mibs_model), x[A], Bin)
@variable(Lower(mibs_model), y1[A], Bin)
@variable(Lower(mibs_model), y2[A], Bin)
@constraint(Upper(mibs_model), sum(x[a] for a in A) >= 2)

@constraints(Lower(mibs_model), begin
    sum(y1[a] for a in A) == 1
    sum(y2[a] for a in A) == 1
    [a in A], y1[a] <= x[a]
    [a in A], y2[a] <= x[a]
end)

@objective(Upper(mibs_model), Min, sum(d[a] * x[a] + r[a] * (y1[a] + y2[a]) for a in A))
@objective(Lower(mibs_model), Min, sum(c1[a] * y1[a] + c2[a] * y2[a] for a in A))

mibs_instance = Instance(MibSMaster(mibs_model), nothing)
mibs_out = JuBiC.repo_local_tempdir("docs", "expert_api"; prefix = "mibs")
mibs_param = MibSparam(false, mibs_out, 60.0)
mibs_param.stats.data["enable_output_logs"] = false

mibs_stats = solve_instance!(mibs_instance, mibs_param)

println("MiBS status: ", mibs_stats.data["MibSStatus"])
println("MiBS objective: ", mibs_stats.data["Opt"])
```

The same pattern applies here:

- `MibSparam(...)` provides the output directory and runtime limit,
- `enable_output_logs = false` disables solver-side debug artifacts,
- and `solve_instance!` returns the run statistics.

The output reports that `MiBS` solved the model to optimality and found
objective value `7`.

```text
MiBS status: Optimal
MiBS objective: 7.0
```

## Next Steps

After this first example, the most relevant follow-up pages are:

- [Core overview](overview.md)
- [Core API reference](api.md)
- [Generalized Benders Cuts (GBC)](gbc.md)
- [Direct MiBS Wrapper](../addon/mibs.md)
