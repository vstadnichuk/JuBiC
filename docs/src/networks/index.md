# JuBiC Networks

One of the original goals of JuBiC was to provide efficient solution methods for
various classes of bilevel network design problems. While JuBiC has since grown
into a general solver framework, it still contains many algorithms dedicated to
special classes of bilevel network design problems. In these problems, a leader,
for example an authority or a network operator, decides which arcs of a network
are open, and the followers, for example carriers or travelers, route their
shipments or trips through the resulting network.

One of the original instance classes are **hazmat network design problems
(HNDP)**. The leader is an authority that decides which roads to forbid for the
transport of hazardous materials. Each carrier then chooses a cost-minimal route
through the remaining network, and the authority minimizes the risk of the
induced routes. Over time, we moved on to further applications such as
**transit network design**, for example the placement of mobility hubs in a
city or the expansion of a public transport network.

JuBiC Networks contains the following components:

- the [bilevel network design model](motivation.md),
- [instance generators](instances.md) for different classes of network design
  problems, with the [list of parameters](../generated/hndp/generators.md),
- functions that build the [bilevel formulation](solvers.md) of a generated
  instance,
- an example of how to deploy specialized subsolvers: the
  [A* routing subsolver](astar_tutorial.md),
- [batch experiments](experiments.md) on generated instances.

!!! note "Location in the repository"
    The Networks code currently lives in `examples/HNDP/`. It is not loaded by
    `using JuBiC`; include `examples/HNDP/hndp_generator.jl` for the instance
    generator and `examples/HNDP/hndp_path_model.jl` for the models.
