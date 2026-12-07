# JuBiC Networks

JuBiC Networks contains the application code for **hazmat network design
problems (HNDP)** from hazardous materials transportation: a leader (for
example an authority) decides which arcs of a network are open for hazmat
transport, and each carrier (follower) routes its shipment through the
resulting network, while the leader minimizes its costs and the risk of the
chosen routes. It is both a
showcase of JuBiC's solvers and the main source of benchmark instances.

Networks provides the parts that are specific to the application:

- instance data and generators (road networks, layered and multimodal
  networks, demand), see [Instances](instances.md) and the
  [generator reference](../generated/hndp/generators.md),
- the bilevel models and their single-level reformulations (arc- and
  path-based models), see [Solver models](solvers.md) and the
  [formulation reference](../generated/hndp/formulations.md),
- problem-specific follower subsolvers, such as the
  [A* routing subsolver](astar_tutorial.md) and the
  [routing oracle example](routing_oracle.md),
- the [HNDP benchmark pipeline](benchmarks.md).

The general solvers live in [Core](../core/index.md) and
[AddOn](../addon/index.md). For example, the path-based model is a compact MIP
built here and solved with the AddOn's compact MIP wrapper.

!!! note "Location in the repository"
    The Networks code currently lives in `examples/HNDP/`. It is not loaded by
    `using JuBiC`; include `examples/HNDP/hndp_model_generation.jl`.

Start with the [motivation](motivation.md).