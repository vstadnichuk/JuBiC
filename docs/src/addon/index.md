# JuBiC AddOn

AddOns are solvers that are not part of JuBiC's own decomposition methods, but
are integrated so that they can be used through the same interface and compared
against JuBiC's solvers in benchmarks:

- [MibS](mibs.md): the external branch-and-cut bilevel solver
  [MibS](https://github.com/coin-or/MibS), used either for the whole bilevel
  problem or as a [bilevel follower subsolver](subsolver_mibs.md) inside BlC
  with automatic big-M.
- [BVH](bvh.md): the decomposition approach of
  [Byeon and Van Hentenryck](https://arxiv.org/abs/1902.04375).
- [Compact MIP wrapper](mip.md): solves single-level reformulations (for
  example strong-duality or path-based models) with JuBiC's statistics and
  logs.
- [Reading MibS input files](mps_aux_input.md): the MPS/AUX file format used by
  MibS and bilevel benchmark libraries, and how JuBiC reads it.

AddOns depend on the Core: they share its parameters, statistics, and status
types, and the MibS subsolver implements the Core subsolver interface.
