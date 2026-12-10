# Network Instance Generation

Over time, we developed a variety of instance generators for different classes
of [bilevel network design problems](motivation.md). They are now combined in
one function, `generate_network_instance(spec)` in
`examples/HNDP/hndp_generator.jl`. An instance consists of four components:

1. the [underlying network](#1.-Underlying-network): a base network, or a
   layer graph built from it (`topology`, `layered`),
2. the [sign of the leader objective](#2.-Sign-of-the-leader-objective)
   (`risk`),
3. the [routing problem of the followers](#3.-Routing-problem-of-the-followers)
   (`routing`),
4. the [decision arcs and the budget](#4.-Decision-arcs-and-budget)
   (`decision_arcs`, `availability_budget_count`).

[Network Instance Parameters](../generated/hndp/generators.md) lists all
parameters and shows how to generate single and multiple instances.

## 1. Underlying network

### Base networks

The base networks are read from network files in the TNTP format of the
[TransportationNetworks](https://github.com/bstabler/TransportationNetworks/)
repository. The following networks are bundled in `examples/data/` and selected
by name:

| `topology` | File |
|---|---|
| `"sioux_falls"` | `SF_DNDP_10_base.txt` |
| `"anaheim"` | `Anaheim_net.tntp` |
| `"berlin_mitte_center"` | `berlin-mitte-center_net.tntp` |
| `"friedrichshain_center"` | `friedrichshain-center_net.tntp` |
| `"ema"` | `EMA_net.tntp` |

For another network, download its `*_net.tntp` file from the repository and set
`topology` to the path of the file. Note that only the network topology is
taken from the file, while all arc parameters (costs, leader costs, weights) and
the followers' origins and destinations are generated randomly from a seed.

### Layer graphs

As an extension of the base network, a layer graph can be constructed from it.
A layer graph connects several layers, each a network on (a subset of) the nodes
of a base network ``(V, E)``, possibly with different properties on each layer,
for example different costs or modes of transport. Formally, let
``L`` be a set of layers, and for each layer ``\ell \in L`` let
``(V^\ell, E^\ell)`` be a network with ``V^\ell \subseteq V``. For each pair of
layers ``\ell \ne \ell'``, let ``T^{\ell\ell'} \subseteq V^\ell \cap V^{\ell'}``
be the nodes where followers can transfer from ``\ell`` to ``\ell'``. The layer
graph ``G = (N, E_L \cup E_T)`` has

- the nodes ``N = \{(v, \ell) : \ell \in L,\ v \in V^\ell\}``,
- the layer arcs ``E_L = \{((v, \ell), (w, \ell)) : \ell \in L,\ (v, w) \in E^\ell\}``,
- the transfer arcs ``E_T = \{((v, \ell), (v, \ell')) : \ell \ne \ell',\ v \in T^{\ell\ell'}\}``.

With `"layered": true`, the generator builds a layer graph with two copies of
the base network: a competitor layer and an operator layer, with transfers at
all nodes in both directions. The origins and destinations of the followers lie
on the competitor layer, and the transfer arcs have zero cost and zero weight.
All other arc parameters are generated randomly in the same way as for the base
network. Additionally, the parameter `beta` rescales the follower costs on the
operator layer to ``\operatorname{round}(\beta c^u_a)``; with ``\beta < 1``, the
operator layer is on average more attractive than the competitor layer.

## 2. Sign of the leader objective

The leader cost ``r^u_a`` of an arc is drawn from ``1, \dots,`` `max_risk`:

- **positive** (`"risk": "positive"`): ``r^u_a \ge 0`` is a risk that the
  leader minimizes, for example in hazmat network design;
- **negative** (`"risk": "negative"`): ``r^u_a \le 0`` is the leader's profit
  from a follower using the arc, for example of a network operator.

With `risk_arcs = "decision"`, only the decision arcs have a leader cost (the
default for layer graphs). With `two_stage = true`, the leader cost equals the
follower cost.

## 3. Routing problem of the followers

Each follower ``u`` routes from its origin ``o_u`` to its destination ``d_u``
through the open arcs. The origin-destination pairs are sampled among the pairs
connected by a directed path; the arc costs are drawn from ``1, \dots,``
`max_cost`. Two routing problems are supported:

- **Shortest path** (`"routing": "shortest_path"`): the follower minimizes its
  cost ``\sum_a c^u_a y^u_a``.
- **Constrained shortest path** (`"routing": "constrained_shortest_path"`):
  additionally, the path weight is bounded, ``\sum_a w^u_a y^u_a \le W_u``. For
  the shortest possible weight ``W_u^{\min}`` of follower ``u`` and the
  reference value ``W^{\max} = |V| \cdot \texttt{max\_weight}``, the bound is

  ```math
  W_u = \left\lceil W_u^{\min} + \alpha \, (W^{\max} - W_u^{\min}) \right\rceil ,
  ```

  so ``\alpha = 0`` (`alpha`) gives the tightest and ``\alpha = 1`` the loosest
  bound.

With `user_parameter_mode = "shared"`, all followers share the same costs,
leader costs, and weights; with `"per_user"`, each follower gets its own.

## 4. Decision arcs and budget

Two parameters influence the decision variables of the leader:

- **Decision arcs** (`decision_arcs`): the arcs ``A`` for which the leader decides
  whether they are open. On a base network, these are all arcs or ``k`` arcs
  picked randomly from the network; on a layer graph, the arcs of the operator
  layer. Each decision arc has a construction cost ``p_a``, drawn from
  `construction_cost_min` to `construction_cost_max`.
- **Budget** (`availability_budget_count` or `availability_budget_fraction`):
  how many decision arcs the leader may open at most, given directly or as a
  fraction of the decision arcs,

  ```math
  B = \left\lfloor \texttt{availability\_budget\_fraction} \cdot |A| \right\rfloor .
  ```

The bilevel formulations of an instance are built as described in
[Models and Formulations](solvers.md).
