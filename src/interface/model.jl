# JuBiC Interface: bilevel modeling with JuMP syntax.
#
# A `JuBiCModel` holds one plain JuMP model for the leader and one plain JuMP
# model per follower. Users write constraints through *views*:
#
#   @variable(Upper(model), x[A], Bin)
#   F = Follower(model, "u1")              # `Lower(model)` is the follower "default"
#   @variable(F, y[A], Bin)
#   @linking(F, [a in A], y[a] <= x[a])
#
# The views forward to the underlying JuMP models, so the result of modeling
# already is JuBiC's decomposed structure (leader + independent followers).
# Solvers never see the views; they receive compiled copies (see compile.jl).

import BilevelJuMP: Upper, Lower

"""
    ModelIssue

A structural problem found while the model was built, for example a leader
constraint that contains follower variables. Issues do not throw; they are
reported by `check_compatibility` and turn a solve into termination status `INVALID_MODEL`.
"""
struct ModelIssue
    code::Symbol
    message::String
end

"""
Data of one follower: its own JuMP model, objective, linking, and optional
follower-specific settings (custom subsolver, big-M).
"""
mutable struct FollowerData
    name::String
    model::JuMP.Model
    objective_sense::MOI.OptimizationSense
    objective::AffExpr
    has_objective::Bool
    resources::Vector{Any}                     # linking resources in insertion order
    links::Dict{Any,Tuple{VariableRef,VariableRef}}  # resource => (y follower variable, x leader variable)
    subsolver::Union{Nothing,Function}
    bilevel_subsolver::Union{Nothing,Function}
    big_m::Union{Nothing,Function}
    general_links::Vector{Tuple{Any,AffExpr,Symbol}}  # (resource key, func, sense) of general linking constraints func <op> 0, as written
    subsolver_zero_leader_weight::Bool  # the custom subsolver answers queries with leader_weight = 0
    value_bound::Union{Nothing,Float64}  # upper bound on the follower objective (BVH), see `set_follower_bound`
end

FollowerData(name::String) = FollowerData(
    name, JuMP.Model(), MOI.MIN_SENSE, zero(AffExpr), false, Any[],
    Dict{Any,Tuple{VariableRef,VariableRef}}(), nothing, nothing, nothing,
    Tuple{Any,AffExpr,Symbol}[], true, nothing,
)

"""
    JuBiCModel(; solver = GBC())

A bilevel model with one leader and any number of independent followers.

Build it with `Upper(model)`, `Follower(model, name)` (or `Lower(model)` for a
single follower) and `@linking`, choose a solver with `set_solver`, and solve
with `optimize!`. The default solver is `GBC()`.
"""
mutable struct JuBiCModel
    leader::JuMP.Model
    upper_sense::MOI.OptimizationSense
    upper_objective::AffExpr
    has_upper_objective::Bool
    followers::Vector{FollowerData}
    big_m::Union{Nothing,Function}             # global big-M: (resource, follower name) -> value
    issues::Vector{ModelIssue}
    solver::Any
    result::Any
    couplings::Vector{Tuple{Any,AffExpr,Symbol}}   # (key, func, sense) of coupling constraints func <op> 0, as written
end

function JuBiCModel(; solver=nothing)
    return JuBiCModel(JuMP.Model(), MOI.MIN_SENSE, zero(AffExpr), false, FollowerData[], nothing, ModelIssue[], solver, nothing,
        Tuple{Any,AffExpr,Symbol}[])
end

function Base.show(io::IO, m::JuBiCModel)
    nlinks = length(_all_resources(m))
    print(io, "JuBiCModel with $(num_variables(m.leader)) leader variable(s), ",
        "$(length(m.followers)) follower(s), $(nlinks) linking resource(s)")
end

############ Views ############

abstract type _LevelView <: JuMP.AbstractModel end

"""View on the leader level of a `JuBiCModel`. Create with `Upper(model)`."""
struct UpperView <: _LevelView
    model::JuBiCModel
end

"""View on one follower of a `JuBiCModel`. Create with `Follower(model, name)` or `Lower(model)`."""
struct FollowerView <: _LevelView
    model::JuBiCModel
    data::FollowerData
end

_backing(v::UpperView) = v.model.leader
_backing(v::FollowerView) = v.data.model

"""
    Upper(model::JuBiCModel)

The leader level. Use it like a JuMP model in `@variable`, `@constraint`,
`@expression` and `@objective`. The leader objective may contain follower
variables; they become the followers' contributions to the leader objective.
"""
Upper(m::JuBiCModel) = UpperView(m)

"""
    Follower(model::JuBiCModel, name) -> FollowerView

The follower named `name` (created on first use). Followers are independent
of each other once the leader decision is fixed.
"""
function Follower(m::JuBiCModel, name)
    sname = string(name)
    for f in m.followers
        f.name == sname && return FollowerView(m, f)
    end
    f = FollowerData(sname)
    push!(m.followers, f)
    return FollowerView(m, f)
end

"""
    Lower(model::JuBiCModel)

Shorthand for the single follower `Follower(model, "default")`, mirroring
BilevelJuMP's `Lower`.
"""
Lower(m::JuBiCModel) = Follower(m, "default")

"""Return the views of all followers of `model` in creation order."""
followers(m::JuBiCModel) = [FollowerView(m, f) for f in m.followers]

Base.getindex(v::_LevelView, name::Symbol) = object_dictionary(_backing(v))[name]
JuMP.object_dictionary(v::_LevelView) = JuMP.object_dictionary(_backing(v))
JuMP.variable_ref_type(::Type{<:_LevelView}) = VariableRef
JuMP.num_variables(v::_LevelView) = JuMP.num_variables(_backing(v))
JuMP.name(v::FollowerView) = v.data.name
JuMP.name(::UpperView) = "Upper"

function JuMP.add_variable(v::_LevelView, variable::JuMP.AbstractVariable, name::String="")
    return JuMP.add_variable(_backing(v), variable, name)
end

############ Helpers to classify variables ############

_owner_label(m::JuBiCModel, var::VariableRef) = begin
    owner = JuMP.owner_model(var)
    owner === m.leader && return :leader
    for f in m.followers
        owner === f.model && return f
    end
    return :unknown
end

_function_variables(f::VariableRef) = VariableRef[f]
_function_variables(f::GenericAffExpr) = collect(keys(f.terms))
_function_variables(f::GenericQuadExpr) = vcat(collect(keys(f.aff.terms)), [p.a for p in keys(f.terms)], [p.b for p in keys(f.terms)])
_function_variables(f::AbstractVector) = reduce(vcat, (_function_variables(fi) for fi in f); init=VariableRef[])
_function_variables(::Any) = VariableRef[]

_constraint_variables(con::JuMP.ScalarConstraint) = _function_variables(con.func)
_constraint_variables(con::JuMP.VectorConstraint) = _function_variables(con.func)
_constraint_variables(::JuMP.AbstractConstraint) = VariableRef[]

"""A placeholder for a constraint JuBiC recorded instead of adding it to a JuMP model."""
struct RecordedConstraintRef
    kind::Symbol
    index::Int
end

############ Constraints ############

function JuMP.add_constraint(v::UpperView, con::JuMP.AbstractConstraint, name::String="")
    m = v.model
    vars = _constraint_variables(con)
    foreign = [var for var in vars if _owner_label(m, var) !== :leader]
    if isempty(foreign)
        return JuMP.add_constraint(m.leader, con, name)
    end
    push!(m.issues, ModelIssue(:coupling_constraint,
        "Leader constraint '$(isempty(name) ? string(JuMP.jump_function(con)) : name)' contains follower variables ($(join(string.(foreign), ", "))). " *
        "Declare leader constraints with follower variables with @coupling(model, ...).",
    ))
    return RecordedConstraintRef(:coupling_constraint, length(m.issues))
end

function JuMP.add_constraint(v::FollowerView, con::JuMP.AbstractConstraint, name::String="")
    m = v.model
    f = v.data
    vars = _constraint_variables(con)
    labels = [_owner_label(m, var) for var in vars]
    if all(l -> l === f, labels)
        return JuMP.add_constraint(f.model, con, name)
    end

    # Linking constraints are declared with @linking only; plain constraints are never reinterpreted.
    if any(l -> l === :leader, labels)
        code = :leader_variable_in_follower
        msg = "Constraint '$(isempty(name) ? string(JuMP.jump_function(con)) : name)' of follower $(f.name) contains leader variables. " *
              "Followers may only depend on the leader through linking constraints, declared with @linking(F, [a in A], y[a] <= x[a])."
    else
        code = :follower_coupling
        msg = "Constraint '$(isempty(name) ? string(JuMP.jump_function(con)) : name)' of follower $(f.name) contains variables of another follower. Followers must be independent."
    end
    push!(m.issues, ModelIssue(code, msg))
    return RecordedConstraintRef(code, length(m.issues))
end

############ Linking ############

function _add_link!(m::JuBiCModel, f::FollowerData, key, y::VariableRef, x::VariableRef)
    _owner_label(m, y) === f || throw(ArgumentError(
        "In the linking of follower $(f.name), the variable $(y) for resource $(repr(key)) is not a variable of this follower.",
    ))
    _owner_label(m, x) === :leader || throw(ArgumentError(
        "In the linking of follower $(f.name), the variable $(x) for resource $(repr(key)) is not a leader variable.",
    ))
    haskey(f.links, key) && throw(ArgumentError(
        "Follower $(f.name) already has a linking constraint for resource $(repr(key)).",
    ))
    for other in m.followers
        other === f && continue
        if haskey(other.links, key) && other.links[key][2] != x
            throw(ArgumentError(
                "Resource $(repr(key)) is linked to leader variable $(other.links[key][2]) by follower $(other.name), but to $(x) by follower $(f.name). A resource must use the same leader variable for all followers.",
            ))
        end
    end
    push!(f.resources, key)
    f.links[key] = (y, x)
    return nothing
end

"""
    add_linking!(F::FollowerView, resources, y, x)

Declare the linking constraints `y[a] <= x[a]` for all `a in resources`,
where `y` are variables of follower `F` and `x` leader variables. The
resource keys `a` identify the linking in cuts, big-M values, and logs.
`y` and `x` may be any containers or functions indexable by the resources.
"""
function add_linking!(F::FollowerView, resources, y, x)
    _get(c, a) = c isa Function ? c(a) : c[a]
    for a in resources
        _add_link!(F.model, F.data, a, _get(y, a), _get(x, a))
    end
    return nothing
end

############ General linking constraints ############
#
# `@linking` accepts any linear constraint with both follower and leader
# variables. It is stored as written; GBC and StrongDuality transform it exactly
# into the basic form `y <= x` when the model is compiled (see
# `_direct_linking_model` in compile.jl), and the compatibility check reports
# constraints a solver cannot handle (BlC accepts only the basic form).

"""Whether `v` only takes the values 0 and 1: binary, or integer with bounds in [0, 1]."""
function _is_binary_valued(v::VariableRef)
    is_binary(v) && return true
    is_integer(v) || return false
    lb = is_fixed(v) ? fix_value(v) : has_lower_bound(v) ? lower_bound(v) : -Inf
    ub = is_fixed(v) ? fix_value(v) : has_upper_bound(v) ? upper_bound(v) : Inf
    return lb >= 0 && ub <= 1
end

"""
    add_linking_constraint!(F::FollowerView, key, func, sense::Symbol)

Declare the linking constraint `func <= 0` (`sense = :le`), `func >= 0` (`:ge`)
or `func == 0` (`:eq`) of follower `F`, where `func` is any affine expression with
at least one variable of `F` and at least one leader variable (other
constraints belong in `@constraint`). The basic form `y - x <= 0` with binary
`y` and `x` becomes the linking of resource `key`. Every other constraint is
stored as written; solvers that need the basic form transform it when the model
is compiled, and the compatibility check reports constraints a solver cannot
handle (see `@linking`).
"""
function add_linking_constraint!(F::FollowerView, key, func, sense::Symbol)
    m, f = F.model, F.data
    sense in (:le, :ge, :eq) || throw(ArgumentError("The sense of a linking constraint must be :le, :ge or :eq."))
    func = convert(AffExpr, func)
    ys = [v for v in keys(func.terms) if _owner_label(m, v) === f]
    xs = [v for v in keys(func.terms) if _owner_label(m, v) === :leader]
    length(ys) + length(xs) == length(func.terms) || throw(ArgumentError(
        "The linking constraint $(func) of follower $(f.name) for resource $(repr(key)) contains variables of another follower or model.",
    ))
    isempty(xs) && throw(ArgumentError(
        "The linking constraint $(func) of follower $(f.name) for resource $(repr(key)) contains no leader variable. Use @constraint(F, ...) instead.",
    ))
    isempty(ys) && throw(ArgumentError(
        "The linking constraint $(func) of follower $(f.name) for resource $(repr(key)) contains no variable of follower $(f.name). Use @constraint(Upper(model), ...) instead.",
    ))

    # the basic form y <= x with binary variables
    if sense == :le && length(ys) == 1 && length(xs) == 1 && iszero(JuMP.constant(func)) &&
       func.terms[ys[1]] == 1 && func.terms[xs[1]] == -1 && _is_binary_valued(ys[1]) && _is_binary_valued(xs[1])
        return _add_link!(m, f, key, ys[1], xs[1])
    end
    (haskey(f.links, key) || any(g -> g[1] == key, f.general_links)) && throw(ArgumentError(
        "Follower $(f.name) already has a linking constraint for resource $(repr(key)).",
    ))
    push!(f.general_links, (key, func, sense))
    return nothing
end

"""
    @linking(F, [a in A], y[a] <= x[a])
    @linking(F, [a in A], lhs <op> rhs)

Declare linking constraints between follower `F` and the leader for all
resources `a in A`. This is the only way a follower may depend on the leader
decision.

The basic form is `y[a] <= x[a]` with binary follower variable `y[a]` and binary
leader variable `x[a]`. More generally, `lhs <op> rhs` (`<=`, `>=` or `==`) may
be any linear constraint with variables of both `F` and the leader, for example
`2y[a] <= 3x[a]`, `y[a] == x[a]`, `y[a] <= 1 - x[a]`, or
`sum(y[a, k] for k in K) <= 4x[a]`. Constraints of a single level belong in
`@constraint`. Linking constraints are stored as written. GBC and
StrongDuality transform them exactly into the basic form when compiling the
model, using complements `1 - y` and `1 - x` and, for constraints with several
variables, follower copies of the leader variables; they need binary leader
variables. BlC accepts only the basic form.
"""
macro linking(F, index, expr)
    (index isa Expr && index.head in (:vect, :vcat) && length(index.args) == 1) ||
        error("@linking: the index set must have the form [a in A].")
    it = index.args[1]
    if it isa Expr && it.head == :call && it.args[1] in (:in, :∈)
        var, set = it.args[2], it.args[3]
    elseif it isa Expr && it.head == :(=)
        var, set = it.args[1], it.args[2]
    else
        error("@linking: the index set must have the form [a in A].")
    end
    senses = Dict(:<= => :le, :≤ => :le, :>= => :ge, :≥ => :ge, :(==) => :eq)
    (expr isa Expr && expr.head == :call && haskey(senses, expr.args[1]) && length(expr.args) == 3) ||
        error("@linking: the linking must be a constraint lhs <= rhs, lhs >= rhs, or lhs == rhs.")
    lhs, rhs = expr.args[2], expr.args[3]
    sense = QuoteNode(senses[expr.args[1]])
    add = GlobalRef(@__MODULE__, :add_linking_constraint!)
    return esc(:(for $var in $set
        $add($F, $var, ($lhs) - ($rhs), $sense)
    end))
end

############ Coupling constraints ############
#
# Coupling constraints are leader constraints that contain follower variables
# (possibly of several followers). They are stored as written. The followers do
# not see them: they restrict which optimal follower responses the leader may
# choose (optimistic setting).

"""
    add_coupling_constraint!(model::JuBiCModel, key, func, sense::Symbol)

Declare the coupling constraint `func <= 0` (`sense = :le`), `func >= 0` (`:ge`)
or `func == 0` (`:eq`), where `func` is an affine expression in leader and
follower variables with at least one follower variable. `key` identifies the
constraint in messages (see `@coupling`).
"""
function add_coupling_constraint!(m::JuBiCModel, key, func, sense::Symbol)
    sense in (:le, :ge, :eq) || throw(ArgumentError("The sense of a coupling constraint must be :le, :ge or :eq."))
    func = convert(AffExpr, func)
    labels = [_owner_label(m, v) for v in keys(func.terms)]
    any(l -> l === :unknown, labels) && throw(ArgumentError(
        "The coupling constraint $(func) for $(repr(key)) contains variables that belong to no level of this model.",
    ))
    any(l -> l isa FollowerData, labels) || throw(ArgumentError(
        "The coupling constraint $(func) for $(repr(key)) contains no follower variable. Use @constraint(Upper(model), ...) instead.",
    ))
    push!(m.couplings, (key, func, sense))
    return nothing
end
add_coupling_constraint!(v::UpperView, key, func, sense::Symbol) = add_coupling_constraint!(v.model, key, func, sense)

"""
    @coupling(model, lhs <op> rhs)
    @coupling(model, [i in I], lhs <op> rhs)

Declare coupling constraints: leader constraints that contain follower
variables, possibly of several followers. `<op>` is `<=`, `>=` or `==`. The
followers do not see these constraints; they restrict which optimal follower
responses the leader may choose. The second form declares one constraint per
`i in I`.
"""
macro coupling(model, args...)
    length(args) in (1, 2) || error("@coupling: use @coupling(model, constraint) or @coupling(model, [i in I], constraint).")
    expr = last(args)
    senses = Dict(:<= => :le, :≤ => :le, :>= => :ge, :≥ => :ge, :(==) => :eq)
    (expr isa Expr && expr.head == :call && haskey(senses, expr.args[1]) && length(expr.args) == 3) ||
        error("@coupling: the coupling must be a constraint lhs <= rhs, lhs >= rhs, or lhs == rhs.")
    lhs, rhs = expr.args[2], expr.args[3]
    sense = QuoteNode(senses[expr.args[1]])
    add = GlobalRef(@__MODULE__, :add_coupling_constraint!)
    length(args) == 1 && return esc(:($add($model, nothing, ($lhs) - ($rhs), $sense)))
    index = args[1]
    (index isa Expr && index.head in (:vect, :vcat) && length(index.args) == 1) ||
        error("@coupling: the index set must have the form [i in I].")
    it = index.args[1]
    if it isa Expr && it.head == :call && it.args[1] in (:in, :∈)
        var, set = it.args[2], it.args[3]
    elseif it isa Expr && it.head == :(=)
        var, set = it.args[1], it.args[2]
    else
        error("@coupling: the index set must have the form [i in I].")
    end
    return esc(:(for $var in $set
        $add($model, $var, ($lhs) - ($rhs), $sense)
    end))
end

"""Add `expr <sense> 0` to `model`."""
function _add_sense_constraint!(model, expr, sense::Symbol)
    sense == :le && return @constraint(model, expr <= 0)
    sense == :ge && return @constraint(model, expr >= 0)
    return @constraint(model, expr == 0)
end

############ Objectives ############

function JuMP.set_objective(v::UpperView, sense::MOI.OptimizationSense, f::Union{Number,AbstractJuMPScalar})
    sense == MOI.FEASIBILITY_SENSE && (f = 0.0)
    m = v.model
    func = f isa Number ? AffExpr(Float64(f)) : convert(AffExpr, f)
    for var in keys(func.terms)
        _owner_label(m, var) === :unknown && throw(ArgumentError(
            "The leader objective contains variable $(var), which belongs to no level of this model.",
        ))
    end
    m.upper_sense = sense == MOI.MAX_SENSE ? MOI.MAX_SENSE : MOI.MIN_SENSE
    m.upper_objective = func
    m.has_upper_objective = true
    return nothing
end

function JuMP.set_objective(v::FollowerView, sense::MOI.OptimizationSense, f::Union{Number,AbstractJuMPScalar})
    sense == MOI.FEASIBILITY_SENSE && (f = 0.0)
    m = v.model
    fd = v.data
    func = f isa Number ? AffExpr(Float64(f)) : convert(AffExpr, f)
    foreign = [var for var in keys(func.terms) if _owner_label(m, var) !== fd]
    if !isempty(foreign)
        push!(m.issues, ModelIssue(:foreign_variable_in_follower_objective,
            "The objective of follower $(fd.name) contains variables that are not variables of this follower ($(join(string.(foreign), ", "))). " *
            "In JuBiC, the follower objective may only depend on follower variables.",
        ))
        for var in foreign
            delete!(func.terms, var)
        end
    end
    fd.objective_sense = sense == MOI.MAX_SENSE ? MOI.MAX_SENSE : MOI.MIN_SENSE
    fd.objective = func
    fd.has_objective = true
    return nothing
end

JuMP.objective_function(v::UpperView) = v.model.upper_objective
JuMP.objective_function(v::FollowerView) = v.data.objective
JuMP.objective_sense(v::UpperView) = v.model.upper_sense
JuMP.objective_sense(v::FollowerView) = v.data.objective_sense

############ Model parameters ############

"""
    set_big_m(F::FollowerView, big_m::Function)
    set_big_m(model::JuBiCModel, big_m::Function)

Set the big-M values of the Benders-like cuts, a model parameter used by
`BlC` (user big-M) and by the bilevel follower subsolver of `BlC` with
automatic big-M. `StrongDuality(product = :big_m)` and `BVH` use `big_m(a)` as
a bound on the dual of the linking constraint of resource `a`.

For a follower, `big_m` is called as `big_m(a)` or, if that method exists,
as the cost-aware `big_m(a, follower_cost, x_values)`. For the whole model,
it is called as `big_m(a, follower_name)`. A follower-specific value takes
precedence over the model-wide one.
"""
function set_big_m(F::FollowerView, big_m::Function)
    F.data.big_m = big_m
    return nothing
end

function set_big_m(m::JuBiCModel, big_m::Function)
    m.big_m = big_m
    return nothing
end

"""
    set_subsolver(F::FollowerView, solve::Function; zero_leader_weight::Bool = true)

Replace the solution of follower `F`'s JuMP model by a custom function
`solve(q::FollowerQuery) -> FollowerResponse` (see `FollowerQuery`). It is used
by `GBC` and by `BlC` with user big-M. The follower's JuMP model (if any) is
still used for the master relaxation (`GBC(partial_decomposition = true)`),
for the high-point relaxation of `BlC`, and by `MibS`.

GBC's separation queries have `leader_weight` 1 (optimality cuts) or 0
(feasibility cuts). If `solve` cannot answer `leader_weight = 0`, pass
`zero_leader_weight = false`; GBC then computes feasibility cuts from a bounded
connector LP with `leader_weight = 1`.
"""
function set_subsolver(F::FollowerView, solve::Function; zero_leader_weight::Bool=true)
    F.data.subsolver = solve
    F.data.subsolver_zero_leader_weight = zero_leader_weight
    return nothing
end

"""
    set_bilevel_subsolver(F::FollowerView, solve::Function)

Set a custom *bilevel* subsolver `solve(q::FollowerQuery) -> FollowerResponse`
for follower `F`. It answers the Benders-like separation, which needs
follower solutions that are optimal for the follower (bilevel feasible): it
chooses resources to block (`FollowerResponse(; blocked = ...)`) and returns
the follower's optimal response to the remaining ones. See `FollowerQuery`.
The user guarantees bilevel feasibility; JuBiC cannot check it.

Needed by `BlC` with automatic big-M (unless a built-in bilevel subsolver is
chosen with `BlC(follower = :jump)` or `:mibs`) and by
`GBC(big_m_with_lc = true)`. Single-level queries keep using the follower's
JuMP model or the subsolver set with `set_subsolver`.
"""
function set_bilevel_subsolver(F::FollowerView, solve::Function)
    F.data.bilevel_subsolver = solve
    return nothing
end

"""
    set_follower_bound(F::FollowerView, M::Real)

Set an upper bound `M` on the objective of follower `F` (in minimization form)
over all leader decisions, a model parameter used by `BVH`. It is the big-M
value of the no-good term of the BVH cuts. Without it, BVH computes a bound
from the follower's LP with the leader decision relaxed.
"""
function set_follower_bound(F::FollowerView, M::Real)
    isfinite(M) || throw(ArgumentError("The follower bound must be finite."))
    F.data.value_bound = Float64(M)
    return nothing
end

has_big_m(m::JuBiCModel, f::FollowerData) = !isnothing(f.big_m) || !isnothing(m.big_m)

############ Derived structure ############

"""Ordered union of all linking resources of all followers."""
function _all_resources(m::JuBiCModel)
    seen = Set{Any}()
    out = Any[]
    for f in m.followers, a in f.resources
        if !(a in seen)
            push!(seen, a)
            push!(out, a)
        end
    end
    return out
end

function _leader_link_var(m::JuBiCModel, a)
    for f in m.followers
        haskey(f.links, a) && return f.links[a][2]
    end
    throw(KeyError(a))
end

"""
    _split_upper_objective(m) -> (leader_part, Dict(follower name => r_f))

Split the leader objective (in minimization form) into the leader-only part and
the contribution `r_f` of each follower.
"""
function _split_upper_objective(m::JuBiCModel)
    sign = m.upper_sense == MOI.MAX_SENSE ? -1.0 : 1.0
    leader = AffExpr(sign * JuMP.constant(m.upper_objective))
    r = Dict{String,AffExpr}(f.name => zero(AffExpr) for f in m.followers)
    for (var, coef) in m.upper_objective.terms
        label = _owner_label(m, var)
        if label === :leader
            add_to_expression!(leader, sign * coef, var)
        elseif label isa FollowerData
            add_to_expression!(r[label.name], sign * coef, var)
        end
    end
    return leader, r
end

"""Follower objective in minimization form."""
_follower_objective(f::FollowerData) =
    f.objective_sense == MOI.MAX_SENSE ? -1.0 * f.objective : copy(f.objective)

"""Sign to convert a minimization objective value back into the user's sense."""
_objective_sign(m::JuBiCModel) = m.upper_sense == MOI.MAX_SENSE ? -1.0 : 1.0

_narrow(v::AbstractVector) = isempty(v) ? Any[] : map(identity, v)
