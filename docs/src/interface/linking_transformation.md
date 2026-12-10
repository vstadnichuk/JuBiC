# Transformation of Linking Constraints

Most solvers in JuBiC require linking constraints in interdiction form

```math
y \le x.
```

If a linking constraint is given in a more
[general form](linking.md#General-linking-constraints), JuBiC applies the
following transformations when compiling the model, in an attempt to transform
it exactly into a family of interdiction constraints. The model you built is not
changed. Which solvers apply them is listed in their requirements on the
[Solvers](solvers.md) page.

Integer variables with bounds in ``[0, 1]`` count as binary variables, here and
in the interdiction form.

## Binary leader variables

### Special case: one binary follower variable

Let ``y`` be a binary follower variable and ``x`` a binary leader variable. JuBiC
uses their complements

- ``\bar y`` (`y_compl`): a binary follower variable with the additional
  follower constraint ``y + \bar y = 1``,
- ``\bar x`` (`x_compl`): a binary leader variable with the additional leader
  constraint ``x + \bar x = 1``.

A constraint ``a y + b x \;\square\; c`` with ``\square \in \{\le, \ge, =\}``
only decides which of the four combinations ``(y, x) \in \{0, 1\}^2`` are
allowed. JuBiC evaluates the constraint, including the constant ``c``, at each
combination, and excludes every violated combination by one interdiction
constraint:

| Violated combination ``(y, x)`` | Interdiction constraint |
|---|---|
| ``(1, 0)`` | ``y \le x`` |
| ``(0, 0)`` | ``\bar y \le x`` |
| ``(1, 1)`` | ``y \le \bar x`` |
| ``(0, 1)`` | ``\bar y \le \bar x`` |

A complement and its additional constraint are only added if an interdiction
constraint uses it, and each complement is shared by all constraints that use
it. Examples:

- ``y = x`` is violated at ``(1, 0)`` and ``(0, 1)`` and becomes ``y \le x``
  and ``\bar y \le \bar x``.
- ``2y \le 3x`` is violated only at ``(1, 0)`` and becomes ``y \le x``.
- ``3y \le 2x`` is violated at ``(1, 0)`` and ``(1, 1)`` and becomes
  ``y \le x`` and ``y \le \bar x``, which forces ``y = 0``.
- ``2y \le 3x - 1`` is violated at ``(0, 0)`` and ``(1, 0)`` and becomes
  ``\bar y \le x`` and ``y \le x``, which forces ``x = 1``.
- ``y + 5 \le x`` is violated at all four combinations and becomes all four
  interdiction constraints. As in the original constraint, the follower then
  has no feasible solution for any leader decision.

### Other constraints

All other constraints

```math
\sum_j a_j \, y_j + \sum_i b_i \, x_i \;\square\; c
```

with arbitrary follower variables ``y_j`` (several, or of any type) and binary
leader variables ``x_i`` are moved into the follower. Each leader variable
``x_i`` is replaced by a binary follower copy ``x^c_i`` (`x_copy`), which gives
the follower constraint

```math
\sum_j a_j \, y_j + \sum_i b_i \, x^c_i \;\square\; c.
```

The copy is linked to the leader variable by the equality ``x^c_i = x_i``,
which has one binary follower variable and one binary leader variable. The
special case above turns it into the interdiction constraints
``x^c_i \le x_i`` and ``\bar x^c_i \le \bar x_i``, with the complements
``\bar x^c_i`` (`x_compl_copy`) and ``\bar x_i``. A follower has one copy per
leader variable, shared by all its constraints.

## Non-binary leader variables

Constraints with non-binary leader variables currently cannot be transformed
into interdiction constraints. The compatibility check reports them as
`:nonbinary_linking`, and the model is not solved with a solver that needs the
interdiction form.

## Computational overhead

The transformations above can introduce a significant number of additional
variables and constraints to your model:

| Transformation | Additional variables | Additional constraints |
|---|---|---|
| Special case, per constraint | — | up to 4 interdiction constraints |
| Complement ``\bar y``, once per follower variable | 1 follower variable | 1 follower constraint |
| Complement ``\bar x``, once per leader variable | 1 leader variable | 1 leader constraint |
| Copy of ``x``, once per leader variable and follower (uses ``\bar x``) | 2 follower variables | 1 follower constraint, 2 interdiction constraints |
| Other constraints, per constraint | — | 1 follower constraint |

!!! tip "The interdiction form is often more efficient"
    The automatic transformation is exact, but a formulation in interdiction
    form usually solves faster than its transformed general counterpart, as it
    needs no complements or copies. For example, ``y_1 + y_2 \le x`` is
    transformed with a copy of ``x`` and the complement ``\bar x`` into
    3 additional variables, 3 additional constraints, and 2 interdiction
    constraints. Written by hand as ``y_1 \le x``, ``y_2 \le x`` and the
    follower constraint ``y_1 + y_2 \le 1``, it needs no additional variables.
