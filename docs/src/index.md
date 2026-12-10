# JuBiC

JuBiC is a wrapper for accessing a variety of solution methods for
mixed-integer programming. It was initially designed for **bilevel
optimization with binary linking variables**, but it applies just as naturally
to, for example, two-stage optimization, and to some extent to more general
bilevel or multilevel settings.

## Problem class

In its most general form, JuBiC considers a bilevel setting: a leader makes
decisions ``x``, and then each follower ``f \in \mathcal F`` responds with their
own decisions ``y^f``. Most algorithms in JuBiC assume that the decisions linking
the two levels are binary. The leader's binary decisions ``x_a`` determine
whether a resource ``a`` is available, and each follower then solves a
combinatorial optimization problem with the resources made available:
follower ``f`` may use resource ``a \in A_f`` (``y^f_a = 1``) only if the leader
made it available (``x_a = 1``). Formally, we can express this as

```math
\begin{aligned}
\min_{x,\;y^f,\, f \in \mathcal F}\quad
    & F(x) + \sum_{f\in\mathcal F} r_f(y^f) \\
\text{s.t.}\quad
    & x \in X, \qquad x_a \in \{0,1\} \quad a \in A = \textstyle\bigcup_f A_f, \\
    & y^f \in \underset{\bar y \in Y_f}{\arg\min}
      \left\{ c_f(\bar y) \;:\; \bar y_a \le x_a,\; \bar y_a \in \{0,1\} \quad a \in A_f \right\}
      \qquad f \in \mathcal F.
\end{aligned}
```

- ``F(x)`` and ``X`` are the leader's objective and constraints.
- ``Y_f`` contains follower ``f``'s remaining constraints, ``c_f`` is the
  follower's objective, and ``r_f`` is the follower's contribution to the
  leader objective.
- The followers are independent of each other once ``x`` is fixed.
- If a follower has several optimal responses, the one best for the leader is
  assumed (optimistic bilevel problem).

## Components

Over time, JuBiC grew into a fairly large software package with multiple
underlying solvers. It gives access both to existing solution methods from
other libraries and to the customized decomposition methods for which JuBiC was
originally developed. Overall, it has the following structure:

```@raw html
<p style="text-align: center;">
  <img src="assets/jubic_components.svg" alt="JuBiC components" style="max-width: 100%;">
</p>
```

- **[Interface](interface/getting_started.md)**: for users who want to use
  JuBiC without being interested in how the underlying solvers work. It offers
  a modeling language that extends the JuMP syntax to the bilevel setting, and
  lets users set generic parameters and choose the solver they want to use.
  To solve your first problem with JuBiC, start with
  [Getting started](interface/getting_started.md).
- **[Core](core/index.md)**: the original JuBiC code, containing the specific
  decomposition solvers. They are based on approximating different kinds of
  value functions with different algorithmic approaches.
- **[AddOn](addon/index.md)**: plugins that make existing solvers and methods (MibS,
  strong-duality reformulation) usable within the overall JuBiC framework.
- **[Benchmark](benchmark/index.md)**: tools for running computational
  experiments, with a variety of functions for the automated collection of
  statistics.
- **[Networks](networks/index.md)**: applications of JuBiC's solvers to the
  hazmat network design problem (HNDP) from hazardous materials transportation
  and its variants, including
  instance generators and customized solution methods.

## Installation

Install the development version of JuBiC from GitHub:

```julia-repl
julia> import Pkg

julia> Pkg.add(url="https://github.com/vstadnichuk/JuBiC", rev="interface")
```

JuBiC's solvers use [Gurobi](https://www.gurobi.com/) for all MIPs and LPs, so
you need a working Gurobi installation and license. The `MibS` solver
additionally needs a working [MibS](https://github.com/coin-or/MibS) binary,
which is installed through `MibS_jll`.

To check that the installation works, run the unit tests of the Interface:

```julia-repl
julia> Pkg.test("JuBiC"; test_args=["interface"])
```

## Citation

If you use JuBiC in research, cite:

> Stadnichuk and Koster (2024), *Solving Multi-Follower Mixed-Integer Bilevel
> Problems with Binary Linking Variables*, Optimization Online.
> [Link](https://optimization-online.org/?p=28877)

## Declaration on AI use

The core of JuBiC, in particular the decomposition algorithms, was initially
written by humans. AI tools (Claude and Codex) were subsequently used
extensively to generate large parts of the code base and of this documentation.
All AI-generated contributions are reviewed and tested. If you nevertheless find
an error or a passage that is hard to read, please contact us, and we will try
to resolve it.

## Contact

JuBiC is an ongoing project, and we are continually improving the code and the
documentation. If you have any questions or suggestions, feel free to contact
us at
[vladimir.stadnichuk@uni-kassel.de](mailto:vladimir.stadnichuk@uni-kassel.de).
