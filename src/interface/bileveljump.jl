# Conversion of a JuBiCModel into a BilevelJuMP.BilevelModel.
#
# The conversion is one-to-one: every leader variable and constraint becomes an
# upper-level variable and constraint, every follower variable and constraint a
# lower-level one, with the same names, bounds, integrality and constraint
# sets. Only the two JuBiC-specific constraint kinds change their form:
#
# - linking constraints (`@linking`) become lower-level constraints;
# - coupling constraints (`@coupling`) become upper-level constraints.
#
# All followers share BilevelJuMP's single lower level. Their objectives are
# added up, which is exact because the followers are independent.

"""
    BilevelJuMPMap

The map from a `JuBiCModel` to the `BilevelJuMP.BilevelModel` built by
`to_bileveljump`.

- `refs[x]`: the BilevelJuMP variable of the JuBiC variable `x` (also for
  containers of variables, such as `refs[y]`).
- `refs[c]`: the BilevelJuMP constraint of the JuBiC constraint `c` (also for
  containers).
- `linking_constraint(refs, F, a)`: the lower-level constraint of the linking
  of follower `F` (a `FollowerView` or its name) for resource `a`.
- `refs.coupling`: the upper-level constraints of the coupling constraints, as
  `key => constraint` pairs in the order of declaration.
"""
struct BilevelJuMPMap
    variables::Dict{VariableRef,BilevelJuMP.BilevelVariableRef}
    constraints::Dict{ConstraintRef,BilevelJuMP.BilevelConstraintRef}
    linking::Dict{Tuple{String,Any},BilevelJuMP.BilevelConstraintRef}
    coupling::Vector{Pair{Any,BilevelJuMP.BilevelConstraintRef}}
end

BilevelJuMPMap() = BilevelJuMPMap(Dict(), Dict(), Dict(), Pair{Any,BilevelJuMP.BilevelConstraintRef}[])

Base.getindex(refs::BilevelJuMPMap, v::VariableRef) = refs.variables[v]
Base.getindex(refs::BilevelJuMPMap, c::ConstraintRef) = refs.constraints[c]
Base.getindex(refs::BilevelJuMPMap, x::AbstractArray) = map(i -> refs[i], x)

"""
    linking_constraint(refs::BilevelJuMPMap, F, a)

The lower-level constraint of the linking of follower `F` (a `FollowerView`
or the follower's name) for resource `a`.
"""
linking_constraint(refs::BilevelJuMPMap, F::FollowerView, a) = refs.linking[(F.data.name, a)]
linking_constraint(refs::BilevelJuMPMap, name, a) = refs.linking[(string(name), a)]

"""`expr` with the variables replaced by their BilevelJuMP variables."""
function _remap_bilevel(expr::GenericAffExpr, vmap)
    out = zero(BilevelJuMP.BilevelAffExpr)
    out.constant = Float64(JuMP.constant(expr))
    for (var, coef) in expr.terms
        add_to_expression!(out, Float64(coef), vmap[var])
    end
    return out
end

"""Add a copy of `var` (bounds, fixed value, start value, integrality, name) to the level `level`."""
function _add_bilevel_variable!(level, var::VariableRef)
    fixed = is_fixed(var)
    info = JuMP.VariableInfo(
        !fixed && has_lower_bound(var), !fixed && has_lower_bound(var) ? lower_bound(var) : NaN,
        !fixed && has_upper_bound(var), !fixed && has_upper_bound(var) ? upper_bound(var) : NaN,
        fixed, fixed ? fix_value(var) : NaN,
        !isnothing(start_value(var)), something(start_value(var), NaN),
        is_binary(var), is_integer(var),
    )
    return JuMP.add_variable(level, JuMP.build_variable(error, info), JuMP.name(var))
end

# Constraints on a single variable that `_add_bilevel_variable!` already copies.
const _VARIABLE_INFO_SETS = (MOI.LessThan{Float64}, MOI.GreaterThan{Float64}, MOI.EqualTo{Float64}, MOI.ZeroOne, MOI.Integer)

"""
Copy the variables and constraints of `src` into the level `level`, filling
`refs`. Constraints keep their set (`<=`, `>=`, `==`, intervals) and name.
"""
function _add_bilevel_block!(level, src::JuMP.Model, refs::BilevelJuMPMap)
    for var in all_variables(src)
        refs.variables[var] = _add_bilevel_variable!(level, var)
    end
    for (F, S) in list_of_constraint_types(src)
        if F == VariableRef
            S in _VARIABLE_INFO_SETS || throw(ArgumentError(
                "BilevelJuMP conversion: constraints of type $(F) in $(S) are not supported."))
            continue
        end
        F == AffExpr || throw(ArgumentError(
            "BilevelJuMP conversion: constraints of type $(F) in $(S) are not supported; only linear constraints are."))
        for con in all_constraints(src, F, S)
            obj = constraint_object(con)
            refs.constraints[con] = JuMP.add_constraint(level,
                JuMP.ScalarConstraint(_remap_bilevel(obj.func, refs.variables), obj.set), JuMP.name(con))
        end
    end
    return refs
end

"""Add `expr <sense> 0` as a named constraint to the level `level`."""
function _add_bilevel_sense_constraint!(level, expr, sense::Symbol, name::String)
    set = sense == :le ? MOI.LessThan(0.0) : sense == :ge ? MOI.GreaterThan(0.0) : MOI.EqualTo(0.0)
    func = copy(expr)
    func.constant = 0.0
    set = MOI.Utilities.shift_constant(set, -JuMP.constant(expr))
    return JuMP.add_constraint(level, JuMP.ScalarConstraint(func, set), name)
end

"""The lower-level objective: the sum of the follower objectives (in the followers' common sense, otherwise minimized)."""
function _bilevel_lower_objective(m::JuBiCModel, vmap)
    senses = unique(f.objective_sense for f in m.followers)
    sense = length(senses) == 1 ? only(senses) : MOI.MIN_SENSE
    objective = zero(BilevelJuMP.BilevelAffExpr)
    for f in m.followers
        obj = length(senses) == 1 ? f.objective : _follower_objective(f)
        add_to_expression!(objective, _remap_bilevel(obj, vmap))
    end
    return sense, objective
end

"""Register the names of the leader's and followers' objects that occur in only one of them."""
function _register_bilevel_names!(bm, m::JuBiCModel, refs::BilevelJuMPMap)
    counts = Dict{Symbol,Int}()
    entries = Dict{Symbol,Any}()
    for model in vcat(m.leader, [f.model for f in m.followers])
        for (name, obj) in object_dictionary(model)
            counts[name] = get(counts, name, 0) + 1
            entries[name] = obj
        end
    end
    mapped(v::VariableRef) = haskey(refs.variables, v)
    mapped(c::ConstraintRef) = haskey(refs.constraints, c)
    mapped(x::AbstractArray) = all(mapped, x)
    mapped(::Any) = false
    for (name, obj) in entries
        counts[name] == 1 && mapped(obj) && (object_dictionary(bm)[name] = refs[obj])
    end
end

"""
    to_bileveljump(model::JuBiCModel, args...; kwargs...) -> (bm, refs)

Convert `model` into a `BilevelJuMP.BilevelModel` `bm`, built as
`BilevelModel(args...; kwargs...)` (for example with an optimizer and a
BilevelJuMP `mode`), and return it with the map `refs::BilevelJuMPMap` from
the variables and constraints of `model` to those of `bm`.

The conversion keeps the model as written: leader variables and constraints
become upper-level ones, follower variables and constraints lower-level ones,
with the same names, bounds, integrality and constraint sets. Linking
constraints become lower-level constraints and coupling constraints upper-level
constraints. All followers form BilevelJuMP's single lower level, whose
objective is the sum of the follower objectives. Names that occur in only one
level or follower are registered in `bm`, so that `bm[:x]` works.

`bm` is a copy: later changes to `model` do not change `bm`, and the reverse.
Custom subsolvers and big-M values have no BilevelJuMP counterpart and are not
converted; a follower that has a custom subsolver but no variables cannot be
converted.
"""
function to_bileveljump(m::JuBiCModel, args...; kwargs...)
    if !isempty(m.issues)
        throw(ArgumentError("The model has structural issues and cannot be converted:\n" *
                            join((i.message for i in m.issues), "\n")))
    end
    for f in m.followers
        !isnothing(f.subsolver) && !_follower_has_model(f) && throw(ArgumentError(
            "Follower $(f.name) is given only by a custom subsolver; BilevelJuMP needs its variables and constraints."))
    end
    bm = BilevelJuMP.BilevelModel(args...; kwargs...)
    refs = BilevelJuMPMap()
    _add_bilevel_block!(Upper(bm), m.leader, refs)
    for f in m.followers
        _add_bilevel_block!(Lower(bm), f.model, refs)
    end
    for f in m.followers
        for a in f.resources
            y, x = f.links[a]
            refs.linking[(f.name, a)] = _add_bilevel_sense_constraint!(Lower(bm),
                refs.variables[y] - refs.variables[x], :le, "linking_$(f.name)[$(a)]")
        end
        for (a, func, sense) in f.general_links
            refs.linking[(f.name, a)] = _add_bilevel_sense_constraint!(Lower(bm),
                _remap_bilevel(func, refs.variables), sense, "linking_$(f.name)[$(a)]")
        end
    end
    for (key, func, sense) in m.couplings
        name = isnothing(key) ? "coupling" : "coupling[$(key)]"
        push!(refs.coupling, key => _add_bilevel_sense_constraint!(Upper(bm),
            _remap_bilevel(func, refs.variables), sense, name))
    end
    JuMP.set_objective(Upper(bm), m.upper_sense, _remap_bilevel(m.upper_objective, refs.variables))
    lower_sense, lower_objective = _bilevel_lower_objective(m, refs.variables)
    JuMP.set_objective(Lower(bm), lower_sense, lower_objective)
    _register_bilevel_names!(bm, m, refs)
    return bm, refs
end
