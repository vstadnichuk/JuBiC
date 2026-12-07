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
end

FollowerData(name::String) = FollowerData(
    name, JuMP.Model(), MOI.MIN_SENSE, zero(AffExpr), false, Any[],
    Dict{Any,Tuple{VariableRef,VariableRef}}(), nothing, nothing, nothing,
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
end

function JuBiCModel(; solver=nothing)
    return JuBiCModel(JuMP.Model(), MOI.MIN_SENSE, zero(AffExpr), false, FollowerData[], nothing, ModelIssue[], solver, nothing)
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
        "Constraints coupling leader and follower variables at the leader level are not supported by the current JuBiC solvers.",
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

"""
    @linking(F, [a in A], y[a] <= x[a])

Declare the linking constraints `y[a] <= x[a]` between follower `F` and the
leader for all resources `a in A`. Both variables must be binary. This is the
only way a follower may depend on the leader decision.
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
    (expr isa Expr && expr.head == :call && expr.args[1] in (:<=, :≤) && length(expr.args) == 3) ||
        error("@linking: the linking must have the form y[a] <= x[a].")
    lhs, rhs = expr.args[2], expr.args[3]
    ylookup = Expr(:->, var, lhs)
    xlookup = Expr(:->, var, rhs)
    return esc(:($(GlobalRef(@__MODULE__, :add_linking!))($F, $set, $ylookup, $xlookup)))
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
automatic big-M.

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
    set_subsolver(F::FollowerView, solve::Function)

Replace the solution of follower `F`'s JuMP model by a custom function
`solve(q::FollowerQuery) -> FollowerResponse` (see `FollowerQuery`). It is used
by `GBC` and by `BlC` with user big-M. The follower's JuMP model (if any) is
still used for the master relaxation (`GBC(partial_decomposition = true)`),
for the high-point relaxation of `BlC`, and by `MibS`.
"""
function set_subsolver(F::FollowerView, solve::Function)
    F.data.subsolver = solve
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
