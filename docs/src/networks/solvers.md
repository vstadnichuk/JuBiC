# Models and Formulations

There are two canonical binary formulations of the followers in
[bilevel network design problems](motivation.md):

- the **arc formulation**, in which each follower decides for each arc whether
  it is used in its route, and
- the **path formulation**, in which a subset of the paths of each follower is
  enumerated and the follower decides which path it selects.

In both formulations, the leader decides with ``x_a \in \{0, 1\}`` which
decision arcs ``a \in A`` are open, pays the construction costs ``p_a``, and
may be restricted by a budget ``B``:

```math
\min_x \; \sum_{a \in A} p_a x_a + \sum_u R_u(x)
\qquad \text{s.t.} \quad \sum_{a \in A} x_a \le B ,
```

where ``R_u(x)`` is the leader cost (for example the risk) of the route chosen
by follower ``u``. Both formulations are built in
[Interface](../interface/getting_started.md) syntax and can be solved with every
JuBiC solver:

```julia
include("examples/HNDP/hndp_path_model.jl")      # also loads the generator code

net = generate_network_instance(Dict("topology" => "sioux_falls", "decision_arcs" => 15, "nusers" => 2))
model = build_hndp_model(net.instance)                   # arc formulation
model, info = build_hndp_path_model(net.instance)        # path formulation
optimize!(model, StrongDuality(product = :big_m))
```

## Arc formulation

Follower ``u`` with origin ``o_u`` and destination ``d_u`` decides with
``y^u_a \in \{0, 1\}`` whether it uses arc ``a \in E``:

```math
\begin{aligned}
\min_{y^u}\quad & \sum_{a \in E} c^u_a y^u_a \\
\text{s.t.}\quad
& \sum_{(v,w) \in E} y^u_{vw} - \sum_{(w,v) \in E} y^u_{wv} =
  \begin{cases} 1 & v = o_u \\ -1 & v = d_u \\ 0 & \text{otherwise} \end{cases}
  \qquad v \in V, \\
& y^u_a \le x_a \qquad a \in A, \\
& \sum_{a \in E} w^u_a y^u_a \le W_u \qquad \text{(constrained shortest path only)}, \\
& y^u_a \in \{0, 1\} \qquad a \in E ,
\end{aligned}
```

and its leader cost is ``R_u(x) = \sum_{a \in E} r^u_a y^u_a``.

`build_hndp_model(hndp; ...)` (`examples/HNDP/hndp_interface.jl`) builds this
formulation, with one follower `"User1"`, `"User2"`, ... per follower. Keywords:

- `availability_budget`: an additional budget on the number of open decision
  arcs; the budget of the instance is always included.
- `big_m_mode`: rule for the big-M values of the linking constraints
  (`hndp_big_m`), default: the cost of the cheapest path without decision arcs.
  `BlC(big_m = :user)` uses them in its cuts and
  `StrongDuality(product = :big_m)` as bounds on the duals.
- `strong_duality = true`: the model is meant for `StrongDuality`; throws an
  error for instances with weight bounds, since the LP relaxation of the
  constrained shortest path problem is not integral.
- `subsolver = :astar`: GBC and BlC solve the follower problems with the
  [A* routing subsolver](astar_tutorial.md) (nonnegative arc costs only).

## Path formulation

Let ``\bar c_u`` be the cost of the cheapest ``o_u``-``d_u`` path of follower
``u`` that uses no decision arc. Only paths that are not more expensive can be
chosen by the follower, so the candidate set is

```math
P_u = \{\, p : p \text{ is an } o_u\text{-}d_u \text{ path},\; c_p \le \bar c_u,\;
      w_p \le W_u \,\},
```

with ``c_p = \sum_{a \in p} c^u_a``, ``r_p = \sum_{a \in p} r^u_a``, and
``w_p = \sum_{a \in p} w^u_a``. Follower ``u`` decides with
``\lambda_p \in \{0, 1\}`` which path it selects:

```math
\begin{aligned}
\min_{\lambda}\quad & \sum_{p \in P_u} c_p \lambda_p \\
\text{s.t.}\quad
& \sum_{p \in P_u} \lambda_p = 1, \\
& \lambda_p \le x_a \qquad p \in P_u,\ a \in p \cap A, \\
& \lambda_p \in \{0, 1\} \qquad p \in P_u ,
\end{aligned}
```

and its leader cost is ``R_u(x) = \sum_{p \in P_u} r_p \lambda_p``. The weight
bound is part of the enumeration, so the LP relaxation of the follower problem
is integral for both routing problems.

`build_hndp_path_model(hndp; ...)` (`examples/HNDP/hndp_path_model.jl`)
enumerates ``P_u`` and builds this formulation. It returns `(model, info)`, where
`info` contains the enumeration time, the number of paths per follower, and
whether the enumeration was complete. Keywords:

- `enumeration_time_limit`: time limit of the enumeration in seconds
  (default 300); if it is exceeded, no model is built (`model === nothing`).
- `use_decision_arc_dominance`: prunes a partial path if another one is not
  worse in cost and weight and uses no more decision arcs (default `true`).

The big-M values are ``\max_p c_p - \hat c`` in the cuts of BlC, with the
current cost ``\hat c``, and ``\max_p c_p - \min_p c_p + 1`` as dual bounds of
`StrongDuality(product = :big_m)`. If no candidate path of a follower contains a
decision arc, the follower is removed in preprocessing and the leader cost of
its path is added to the leader objective as a constant.
