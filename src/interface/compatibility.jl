# Structural compatibility of a JuBiCModel with a solver.
#
# `check_compatibility` never throws for modeling problems. It returns a
# report whose status decides whether `optimize!` compiles the model
# (COMPATIBLE / COMPATIBLE_WITH_WARNINGS) or stops with termination status INVALID_MODEL.

"""
Outcome of a compatibility check.

- `COMPATIBLE`: the solver can be used as configured.
- `COMPATIBLE_WITH_WARNINGS`: the solver can be used, but a fallback or
  default was applied (see the report's warnings).
- `INCOMPATIBLE`: the model cannot be solved with this solver.
"""
@enum CompatibilityStatus COMPATIBLE COMPATIBLE_WITH_WARNINGS INCOMPATIBLE

"""One finding of a compatibility check (`severity` is `:warning` or `:error`)."""
struct CompatibilityIssue
    severity::Symbol
    code::Symbol
    message::String
end

"""
    CompatibilityReport

Result of `check_compatibility(model, solver)`.

# Fields
- `solver::String`: name of the checked solver.
- `status::CompatibilityStatus`
- `issues::Vector{CompatibilityIssue}`: warnings and errors.
- `decisions::Dict{Symbol,Any}`: how the solver will run, for example
  `:blc_mode => :user` or `:follower_subsolver => :mibs`.
"""
struct CompatibilityReport
    solver::String
    status::CompatibilityStatus
    issues::Vector{CompatibilityIssue}
    decisions::Dict{Symbol,Any}
end

errors(r::CompatibilityReport) = [i for i in r.issues if i.severity == :error]
warnings(r::CompatibilityReport) = [i for i in r.issues if i.severity == :warning]
is_compatible(r::CompatibilityReport) = r.status != INCOMPATIBLE

function Base.show(io::IO, r::CompatibilityReport)
    print(io, "CompatibilityReport($(r.solver): $(r.status)")
    for i in r.issues
        print(io, "\n  [$(i.severity)] $(i.code): $(i.message)")
    end
    print(io, ")")
end

mutable struct _ReportBuilder
    issues::Vector{CompatibilityIssue}
    decisions::Dict{Symbol,Any}
end
_ReportBuilder() = _ReportBuilder(CompatibilityIssue[], Dict{Symbol,Any}())
_error!(b::_ReportBuilder, code, msg) = push!(b.issues, CompatibilityIssue(:error, code, msg))
_warning!(b::_ReportBuilder, code, msg) = push!(b.issues, CompatibilityIssue(:warning, code, msg))

function _finish(b::_ReportBuilder, solver)
    status = any(i -> i.severity == :error, b.issues) ? INCOMPATIBLE :
             any(i -> i.severity == :warning, b.issues) ? COMPATIBLE_WITH_WARNINGS : COMPATIBLE
    return CompatibilityReport(solver_name(solver), status, b.issues, b.decisions)
end

const _SUPPORTED_SETS = Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64},MOI.EqualTo{Float64},MOI.Interval{Float64}}

"""Report constraints that JuBiC cannot copy between models (only linear constraints are supported)."""
function _check_constraint_types!(b::_ReportBuilder, model::JuMP.Model, owner::AbstractString)
    for (F, S) in list_of_constraint_types(model)
        if F == VariableRef
            S <: Union{_SUPPORTED_SETS,MOI.ZeroOne,MOI.Integer} && continue
        elseif F == AffExpr
            S <: _SUPPORTED_SETS && continue
        end
        _error!(b, :unsupported_constraint,
            "$(owner) has constraints of type $(F)-in-$(S). JuBiC currently supports linear constraints and variable bounds/integrality only.")
    end
end

"""Checks every bilevel JuBiC solver needs."""
function _check_bilevel_structure!(b::_ReportBuilder, m::JuBiCModel)
    for issue in m.issues
        _error!(b, issue.code, issue.message)
    end
    if isempty(m.followers)
        _warning!(b, :no_followers, "The model has no follower; the leader problem is solved as a single-level MIP.")
    end
    m.has_upper_objective || _warning!(b, :no_leader_objective, "No leader objective was set; the leader objective is 0.")
    _check_constraint_types!(b, m.leader, "The leader")

    for f in m.followers
        f.has_objective || _warning!(b, :no_follower_objective, "Follower $(f.name) has no objective; it is treated as a feasibility problem (objective 0).")
        if isempty(f.resources) && isempty(f.general_links)
            _error!(b, :no_linking,
                "Follower $(f.name) has no linking with the leader. Declare it with @linking(F, [a in A], y[a] <= x[a]).")
        end
        _check_constraint_types!(b, f.model, "Follower $(f.name)")
    end
end

"""GBC, BlC, and StrongDuality need binary linking: `y <= x` with binary `y` and `x`, and binary leader variables in general linking constraints."""
function _check_binary_linking!(b::_ReportBuilder, m::JuBiCModel, s)
    for f in m.followers
        for a in f.resources
            y, x = f.links[a]
            _is_binary_valued(x) || _error!(b, :nonbinary_linking, "$(solver_name(s)) needs binary linking, but the leader linking variable $(x) of resource $(repr(a)) is not binary. Use MibS().")
            _is_binary_valued(y) || _error!(b, :nonbinary_linking, "$(solver_name(s)) needs binary linking, but the linking variable $(y) of follower $(f.name) for resource $(repr(a)) is not binary.")
        end
        for (a, func, _) in f.general_links, x in keys(func.terms)
            JuMP.owner_model(x) === m.leader && !_is_binary_valued(x) && _error!(b, :nonbinary_linking,
                "$(solver_name(s)) needs binary leader variables in linking constraints, but $(x) in the linking constraint of follower $(f.name) for resource $(repr(a)) is not binary. Use MibS().")
        end
    end
end

_follower_has_model(f::FollowerData) = num_variables(f.model) > 0

"""Record the general linking constraints the solver transforms when compiling: `:transformed_linking => Dict(follower => keys)`."""
function _note_linking_transformation!(b::_ReportBuilder, m::JuBiCModel)
    transformed = Dict(f.name => [g[1] for g in f.general_links] for f in m.followers if !isempty(f.general_links))
    isempty(transformed) || (b.decisions[:transformed_linking] = transformed)
end

"""Solvers without the automatic transformation (BlC) need all linking constraints in interdiction form `y <= x`."""
function _check_interdiction_linking!(b::_ReportBuilder, m::JuBiCModel, s)
    for f in m.followers
        isempty(f.general_links) && continue
        _error!(b, :general_linking,
            "$(solver_name(s)) needs linking constraints in interdiction form y <= x, but follower $(f.name) has the general linking constraints " *
            "$(join((repr(g[1]) for g in f.general_links), ", ")). Write them in interdiction form, or use GBC() or StrongDuality().")
    end
end

"""Custom subsolvers answer queries over the user's resources; general linking constraints are transformed into other resources."""
function _check_general_linking_subsolvers!(b::_ReportBuilder, m::JuBiCModel)
    for f in m.followers
        isempty(f.general_links) && continue
        (isnothing(f.subsolver) && isnothing(f.bilevel_subsolver)) && continue
        _error!(b, :general_linking_custom_subsolver,
            "Follower $(f.name) has general linking constraints and a custom subsolver. To use custom subsolvers, give the linking constraints in interdiction form y <= x.")
    end
end

"""
    check_compatibility(model::JuBiCModel, solver = selected_solver(model)) -> CompatibilityReport

Check whether `model` can be solved by `solver`, which fallbacks apply, and
why not if it cannot. `optimize!` runs this check first.
"""
check_compatibility(m::JuBiCModel) = check_compatibility(m, selected_solver(m))

function check_compatibility(m::JuBiCModel, s::GBC)
    b = _ReportBuilder()
    _check_bilevel_structure!(b, m)
    _check_binary_linking!(b, m, s)
    _check_general_linking_subsolvers!(b, m)
    _note_linking_transformation!(b, m)
    isempty(m.couplings) || _error!(b, :coupling_constraint,
        "GBC does not support coupling constraints, but the model has $(length(m.couplings)). Use BlC(), StrongDuality(), or MibS().")
    for f in m.followers
        isnothing(f.subsolver) && !_follower_has_model(f) &&
            _error!(b, :empty_follower, "Follower $(f.name) has neither variables nor a custom subsolver.")
        if s.big_m_with_lc && isnothing(f.bilevel_subsolver)
            _error!(b, :missing_bilevel_subsolver,
                "GBC(big_m_with_lc = true) needs bilevel-feasible separations, so follower $(f.name) needs a bilevel subsolver. " *
                "Set one with set_bilevel_subsolver(F, f), or use big_m_with_lc = false.")
        end
        if s.partial_decomposition && !_follower_has_model(f)
            _warning!(b, :no_partial_decomposition,
                "Follower $(f.name) has no JuMP model (only a custom subsolver), so it is not added to the master relaxation.")
        end
        b.decisions[Symbol("subsolver_", f.name)] = isnothing(f.subsolver) ? :jump_model : :custom
        if s.big_m_with_lc && !isnothing(f.bilevel_subsolver)
            b.decisions[Symbol("bilevel_subsolver_", f.name)] = :custom
        end
    end
    b.decisions[:partial_decomposition] = s.partial_decomposition
    return _finish(b, s)
end
function check_compatibility(m::JuBiCModel, s::BlC)
    b = _ReportBuilder()
    s.big_m in (:user, :auto, :auto_if_missing) ||
        _error!(b, :invalid_parameter, "BlC(big_m = $(repr(s.big_m))) is not supported. Use :user, :auto, or :auto_if_missing.")
    s.follower in (:auto, :jump, :mibs) ||
        _error!(b, :invalid_parameter, "BlC(follower = $(repr(s.follower))) is not supported. Use :auto, :jump, or :mibs.")
    _check_bilevel_structure!(b, m)
    _check_binary_linking!(b, m, s)
    _check_interdiction_linking!(b, m, s)

    # BlC forms its cuts over all resources; followers linked to only some of
    # them are padded with unused dummy linking variables when compiling.
    for f in m.followers
        _follower_has_model(f) || _error!(b, :empty_follower,
            "Follower $(f.name) has no JuMP model. BlC needs the follower model for the high-point relaxation.")
    end

    missing_big_m = [f.name for f in m.followers if !has_big_m(m, f)]
    mode = s.big_m
    if mode == :user && !isempty(missing_big_m)
        _warning!(b, :missing_big_m,
            "BlC(big_m = :user) needs the model parameter big-M, but it is not set for follower(s) $(join(missing_big_m, ", ")). " *
            "Falling back to automatic big-M generation. Set it with set_big_m(...), or use BlC(big_m = :auto) to silence this warning.")
        mode = :auto
    elseif mode == :auto_if_missing
        mode = isempty(missing_big_m) ? :user : :auto
    end
    b.decisions[:blc_mode] = mode

    if mode == :user
        for f in m.followers
            # Custom subsolvers are supported: user-big-M BlC only solves followers for fixed leader decisions.
            b.decisions[Symbol("subsolver_", f.name)] = isnothing(f.subsolver) ? :jump_model : :custom
        end
    else
        # Automatic big-M generation needs a bilevel subsolver for every follower:
        # a custom one (set_bilevel_subsolver) or an explicitly chosen built-in one.
        for f in m.followers
            choice = if s.follower == :auto
                isnothing(f.bilevel_subsolver) ? nothing : :custom
            else
                isnothing(f.bilevel_subsolver) || _warning!(b, :bilevel_subsolver_ignored,
                    "BlC(follower = $(repr(s.follower))) uses the built-in bilevel subsolver; the custom bilevel subsolver of follower $(f.name) is ignored.")
                s.follower
            end
            if isnothing(choice)
                _error!(b, :missing_bilevel_subsolver,
                    "BlC with automatic big-M needs a bilevel subsolver for follower $(f.name). Set one with set_bilevel_subsolver(F, f), " *
                    "choose a built-in one with BlC(follower = :jump) (needs big-M values) or BlC(follower = :mibs), " *
                    "or set big-M values with set_big_m and use BlC(big_m = :user).")
                continue
            end
            if choice == :jump && !has_big_m(m, f)
                _error!(b, :missing_big_m,
                    "BlC(follower = :jump) uses a bilevel JuMP subsolver that itself needs big-M values, which are missing for follower $(f.name). " *
                    "Set them with set_big_m(...), or use a custom bilevel subsolver or follower = :mibs.")
            end
            if choice in (:jump, :mibs) && !isnothing(f.subsolver)
                _warning!(b, :subsolver_ignored,
                    "The built-in bilevel subsolver of follower $(f.name) uses its JuMP model; the custom single-level subsolver is ignored.")
            end
            b.decisions[Symbol("bilevel_subsolver_", f.name)] = choice
        end
        b.decisions[:follower_subsolver] = s.follower
    end
    return _finish(b, s)
end
function check_compatibility(m::JuBiCModel, s::MibS)
    b = _ReportBuilder()
    _check_bilevel_structure!(b, m)
    for f in m.followers
        _follower_has_model(f) || _error!(b, :empty_follower, "Follower $(f.name) has no JuMP model, which MibS needs.")
        (isnothing(f.subsolver) && isnothing(f.bilevel_subsolver)) || _warning!(b, :subsolver_ignored, "MibS solves the JuMP model of follower $(f.name); its custom subsolvers are ignored.")
    end
    if length(m.followers) > 1
        _warning!(b, :followers_merged, "MibS supports a single lower level, so the $(length(m.followers)) followers are merged into one.")
    end
    return _finish(b, s)
end

function check_compatibility(m::JuBiCModel, s::StrongDuality)
    b = _ReportBuilder()
    s.product in (:indicator, :big_m) ||
        _error!(b, :invalid_parameter, "StrongDuality(product = $(repr(s.product))) is not supported. Use :indicator or :big_m.")
    _check_bilevel_structure!(b, m)
    _check_binary_linking!(b, m, s)
    _note_linking_transformation!(b, m)
    for f in m.followers
        if !_follower_has_model(f)
            _error!(b, :empty_follower, "Follower $(f.name) has no JuMP model, which the strong-duality reformulation needs.")
            continue
        end
        (isnothing(f.subsolver) && isnothing(f.bilevel_subsolver)) ||
            _warning!(b, :subsolver_ignored, "StrongDuality reformulates the JuMP model of follower $(f.name); its custom subsolvers are ignored.")
        if s.product == :big_m && !has_big_m(m, f)
            _error!(b, :missing_big_m,
                "StrongDuality(product = :big_m) needs big-M values bounding the duals of follower $(f.name). Set them with set_big_m(...), or use product = :indicator.")
        end
    end
    b.decisions[:product] = s.product
    return _finish(b, s)
end

"""
    _coupling_components(m) -> Vector{Vector{Int}}

Group the followers of `m` (by index) into the connected components of the
coupling graph: two followers are adjacent if a coupling constraint contains
variables of both. Coupling constraints with variables of a single follower do
not merge followers.
"""
function _coupling_components(m::JuBiCModel)
    n = length(m.followers)
    parent = collect(1:n)
    root(i) = parent[i] == i ? i : (parent[i] = root(parent[i]))
    index = Dict(f.name => i for (i, f) in enumerate(m.followers))
    for (_, func, _) in m.couplings
        members = unique(index[l.name] for l in (_owner_label(m, v) for v in keys(func.terms)) if l isa FollowerData)
        for i in members[2:end]
            parent[root(i)] = root(members[1])
        end
    end
    groups = Dict{Int,Vector{Int}}()
    for i in 1:n
        push!(get!(groups, root(i), Int[]), i)
    end
    return sort!(collect(values(groups)); by=first)
end

"""
The leader variable of a linking constraint `y - x <= 0` (one follower and one
leader variable with coefficients 1 and -1, no constant), or `nothing`. With a
continuous `y`, `@linking(F, y[a] <= x[a])` is stored in this form as a general
linking constraint.
"""
function _interdiction_leader(m::JuBiCModel, func::AffExpr, sense::Symbol)
    (sense == :le && length(func.terms) == 2 && iszero(JuMP.constant(func))) || return nothing
    coefs = Dict(_owner_label(m, v) === :leader ? :x => (v, c) : :y => (v, c) for (v, c) in func.terms)
    (haskey(coefs, :x) && haskey(coefs, :y) && coefs[:y][2] == 1 && coefs[:x][2] == -1) || return nothing
    return coefs[:x][1]
end

"""The resources of follower `f` for BVH: resource => leader variable of the links in interdiction form."""
function _bvh_resources(m::JuBiCModel, f::FollowerData)
    resources = Dict{Any,VariableRef}(a => f.links[a][2] for a in f.resources)
    for (a, func, sense) in f.general_links
        x = _interdiction_leader(m, func, sense)
        isnothing(x) || (resources[a] = x)
    end
    return resources
end

function check_compatibility(m::JuBiCModel, s::BVH)
    b = _ReportBuilder()
    _check_bilevel_structure!(b, m)
    for f in m.followers
        isnothing(f.subsolver) && continue
        other = [a for (a, func, sense) in f.general_links if isnothing(_interdiction_leader(m, func, sense))]
        isempty(other) || _error!(b, :general_linking_custom_subsolver,
            "Follower $(f.name) has a custom subsolver and linking constraints that are not of the form y <= x " *
            "($(join(repr.(other), ", "))). To use custom subsolvers, give the linking constraints in interdiction form y <= x.")
    end
    for f in m.followers
        if !_follower_has_model(f)
            _error!(b, :empty_follower, "Follower $(f.name) has no JuMP model, which BVH needs for its LP.")
            continue
        end
        integers = [v for v in all_variables(f.model) if is_binary(v) || is_integer(v)]
        isempty(integers) || _error!(b, :integer_follower,
            "BVH needs LP followers, but follower $(f.name) has the integer variable(s) $(join(string.(first(integers, 5)), ", "))" *
            (length(integers) > 5 ? ", ..." : "") * ". Declare the follower variables continuous " *
            "(a linking constraint y[a] <= x[a] may have a continuous y[a]).")
        for a in f.resources
            x = f.links[a][2]
            _is_binary_valued(x) || _error!(b, :nonbinary_linking,
                "BVH needs binary leader variables in linking constraints, but $(x) of resource $(repr(a)) is not binary.")
        end
        for (a, func, _) in f.general_links, x in keys(func.terms)
            JuMP.owner_model(x) === m.leader && !_is_binary_valued(x) && _error!(b, :nonbinary_linking,
                "BVH needs binary leader variables in linking constraints, but $(x) in the linking constraint of follower $(f.name) for resource $(repr(a)) is not binary.")
        end
        isnothing(f.bilevel_subsolver) || _warning!(b, :bilevel_subsolver_ignored,
            "BVH does not use bilevel subsolvers; the bilevel subsolver of follower $(f.name) is ignored.")
        b.decisions[Symbol("subsolver_", f.name)] = isnothing(f.subsolver) ? :jump_model : :custom
    end
    b.decisions[:followers] = Dict(join((m.followers[i].name for i in g), "+") => [m.followers[i].name for i in g]
                                   for g in _coupling_components(m))
    b.decisions[:partial_decomposition] = s.partial_decomposition
    # big-M values bound the duals of the linking constraints: classical cuts without no-good term
    dual_bounds = String[]
    for f in m.followers
        has_big_m(m, f) || continue
        other = [a for (a, func, sense) in f.general_links if isnothing(_interdiction_leader(m, func, sense))]
        big_m = _big_m_function(m, f)
        keys_f = _bvh_linking_keys(f)
        if !isempty(keys_f) && !applicable(big_m, first(keys_f))
            _warning!(b, :dual_bounds_ignored,
                "The big-M function of follower $(f.name) has no method big_m(a), which BVH uses as the bound on the dual " *
                "of the linking constraint of resource a. BVH uses the no-good form for this follower.")
        elseif isempty(other)
            push!(dual_bounds, f.name)
        else
            _warning!(b, :dual_bounds_ignored,
                "The big-M values of follower $(f.name) bound only the duals of linking constraints y <= x, but it has " *
                "other linking constraints ($(join(repr.(other), ", "))). BVH uses the no-good form for this follower.")
        end
    end
    b.decisions[:dual_bounds] = dual_bounds
    return _finish(b, s)
end

function check_compatibility(m::JuBiCModel, s::AbstractJuBiCSolver)
    b = _ReportBuilder()
    _error!(b, :unknown_solver, "No compatibility check is implemented for solver $(solver_name(s)).")
    return _finish(b, s)
end
