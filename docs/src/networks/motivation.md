# Bilevel Network Design

Formally, we define the considered bilevel network design problems as follows.
Let ``G = (V, E)`` be a directed graph and let ``A \subseteq E`` be the set of
decision arcs controlled by the leader. The leader chooses

```math
x_a \in \{0,1\} \qquad a \in A,
```

where ``x_a = 1`` means that arc ``a`` is open. Arcs in ``E \setminus A`` are
always open.

For each follower ``u``, let ``o_u`` be the origin, ``d_u`` the destination,
``c^u_a`` the follower cost of arc ``a``, ``r^u_a`` the leader's cost (for
example the risk) induced by arc ``a``, and optionally ``w^u_a`` an arc weight
with a path-weight bound ``W_u``.

In the arc-flow view, follower ``u`` solves

```math
\begin{aligned}
\min_{y^u}\quad & \sum_{a \in E} c^u_a y^u_a \\
\text{s.t.}\quad
& y^u \text{ is an } o_u\text{-}d_u \text{ path flow}, \\
& y^u_a \le x_a \qquad a \in A, \\
& \sum_{a \in E} w^u_a y^u_a \le W_u \qquad \text{if a weight bound is used.}
\end{aligned}
```

The leader minimizes the construction costs ``p_a`` of the open arcs plus the
costs induced by the followers' routes:

```math
\min_x \sum_{a \in A} p_a x_a
      + \sum_u \sum_{a \in E} r^u_a y^u_a .
```

The leader may additionally be restricted by a budget on the number of open
decision arcs, see [Network Instance Generation](instances.md#4.-Decision-arcs-and-budget).
