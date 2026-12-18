using JuMP

### Constructor and basic functions ###
struct ConSubsolCut
    res::AbstractVector  # List of ressources used by solution
    objL2::Number  # L2 solution value, i.e, cost
    objL1::Number  # L1 solution value, i.e., risk
end

function Base.:(==)(scs1::ConSubsolCut, scs2::ConSubsolCut)
    if _same_objective_value(scs1.objL2, scs2.objL2) && _same_objective_value(scs1.objL1, scs2.objL1)
        for r1 in scs1.res
            if !(r1 in scs2.res)
                return false
            end
        end
        for r2 in scs2.res
            if !(r2 in scs1.res)
                return false
            end
        end
        return true
    end
    return false
end

"""
    AbstractConnectorLP{T}

The connector LP of one follower: the Benders subproblem of the generalized Benders cuts.
For a master solution x̄ with follower optimum p̄ (cost c̄), the connector LP is

    max s - Σ_a x̄_a k_a - c̄ g   s.t.  s - Σ_{a ∈ E_p} k_a - c_p g ≤ γ_p  for all follower solutions p,  k, g ≥ 0,

and its Dantzig-Wolfe primal is

    min Σ_p γ_p f_p   s.t.  Σ_p f_p = 1 [s],  Σ_{p ∋ a} f_p ≤ x̄_a [k_a],  Σ_p c_p f_p ≤ c̄ [g],  f ≥ 0.

`ConnectorLP` (alias `ConnectorLPDual`) solves the first LP with row generation,
`ConnectorLPPrimal` the second with column generation; both price with `separation!`.
Both keep the found follower solutions in `my_subsolutions` and store the current dual
point `(s, k, g)` in `numeric_state[:point]`, from which the cuts are built.
"""
abstract type AbstractConnectorLP{T} end

"""
The connector LP of one follower, solved as the dual LP in `(s, k, g)` with row generation.
"""
struct ConnectorLP{T} <: AbstractConnectorLP{T}
    lp::Model  # The lp model. Variables should be registered as :s, :k[A], :g
    A::Vector{T}  # Iterable of resources
    link_vars::Dict{T,VariableRef}  # The linking variables (from master) as dict. Keys=A
    sub_solver::SubSolver  # The sub_solver that is used to solve the sub_problem
    lower_bound_obj_contribution::Number  # The lower bound on the contribution to the first level objective function

    blc_cut_generator::Union{ConnectorLP_BlC, Nothing}  # subroutine for generating BlC cut coefficients required for better GBC cut coefficients
    my_subsolutions::AbstractVector{ConSubsolCut}  # the storage of found solutions of subproblem used to generate cuts. Should be init with empty list

    g_round_digits::Int  # we round obtained g-value to this digits (see 'ceil' docu of digits). It ensures numerical stability while weakening cuts.
    numeric_state::Dict{Symbol,Any}  # stores temporary numerical diagnostics/overrides for the current connector solve
end

const ConnectorLPDual = ConnectorLP

"""
The connector LP of one follower, solved as the restricted Dantzig-Wolfe primal with
column generation. The cut coefficients `(s, k, g)` are the duals of the rows `conv`,
`res` and `cost`. The columns `mu` and `w` are fixed to zero except in the Pareto
phase (`mu`, homogenization of the dualized Pareto LP) and in phase 1 of a
feasibility cut (`w`, artificial column of the convexity row).
"""
struct ConnectorLPPrimal{T} <: AbstractConnectorLP{T}
    lp::Model
    A::Vector{T}
    link_vars::Dict{T,VariableRef}
    sub_solver::SubSolver
    lower_bound_obj_contribution::Number
    blc_cut_generator::Union{ConnectorLP_BlC,Nothing}
    my_subsolutions::AbstractVector{ConSubsolCut}
    g_round_digits::Int
    numeric_state::Dict{Symbol,Any}

    columns::Vector{VariableRef}  # columns[i] belongs to my_subsolutions[i]
    conv::ConstraintRef
    res::Dict{T,ConstraintRef}
    cost::ConstraintRef
    mu::VariableRef
    w::VariableRef
end

function name(clp::AbstractConnectorLP)
    return name(clp.sub_solver)
end

function _reset_numeric_state!(subLP::AbstractConnectorLP)
    core = get(subLP.numeric_state, :core_point, nothing)   # kept across solves (PARETO_CORE_POINT)
    empty!(subLP.numeric_state)
    isnothing(core) || (subLP.numeric_state[:core_point] = core)
    return nothing
end

"""
    _core_point(subLP) -> Dict

Core point `x°` of the connector over its resources (`PARETO_CORE_POINT`). It
starts at 0.5 and moves halfway to every accepted master solution
(`_update_core_point!`), as proposed by Papadakos (2008).
"""
_core_point(subLP::AbstractConnectorLP) =
    get!(() -> Dict{Any,Float64}(a => 0.5 for a in subLP.A), subLP.numeric_state, :core_point)

function _update_core_point!(subLP::AbstractConnectorLP, x_vals)
    core = _core_point(subLP)
    for a in subLP.A
        core[a] = 0.5 * (core[a] + Float64(x_vals[a]))
    end
    return nothing
end

"""
    _current_point(subLP)

The dual point `(s, k, g)` of the last connector solve as a `Dict` with keys `:s`, `:g`, `:k`
(`:k` maps resources to values). For an unbounded dual LP, it is the ray scaled to `s = 1`.
"""
function _current_point(subLP::AbstractConnectorLP)
    point = get(subLP.numeric_state, :point, nothing)
    isnothing(point) && _store_point!(subLP)
    return subLP.numeric_state[:point]
end

_point_s(subLP::AbstractConnectorLP) = _current_point(subLP)[:s]
_point_g(subLP::AbstractConnectorLP) = _current_point(subLP)[:g]
_point_k(subLP::AbstractConnectorLP) = _current_point(subLP)[:k]

function _store_point!(subLP::ConnectorLP)
    if get(subLP.numeric_state, :ray, false)
        sval = Float64(value(subLP.lp[:s]))
        sval > 0 || throw(NumericalIssueException(
            "The unbounded ray of ConnectorLP $(name(subLP)) has s=$(sval) <= 0.",
            "Terminate_Numerics",
        ))
        subLP.numeric_state[:point] = Dict{Symbol,Any}(
            :s => 1.0,
            :g => max(0.0, Float64(value(subLP.lp[:g]))) / sval,
            :k => Dict(a => max(0.0, Float64(value(subLP.lp[:k][a]))) / sval for a in subLP.A),
        )
        return nothing
    end
    subLP.numeric_state[:point] = Dict{Symbol,Any}(
        :s => Float64(value(subLP.lp[:s])),
        :g => Float64(value(subLP.lp[:g])),
        :k => Dict(a => Float64(value(subLP.lp[:k][a])) for a in subLP.A),
    )
    return nothing
end

function _store_point!(subLP::ConnectorLPPrimal)
    subLP.numeric_state[:point] = Dict{Symbol,Any}(
        :s => Float64(dual(subLP.conv)),
        :g => max(0.0, -Float64(dual(subLP.cost))),
        :k => Dict(a => max(0.0, -Float64(dual(subLP.res[a]))) for a in subLP.A),
    )
    return nothing
end

function _connector_solution_snapshot(subLP::AbstractConnectorLP)
    point = _current_point(subLP)
    return Dict{Symbol,Any}(:s => point[:s], :g => point[:g], :k => copy(point[:k]))
end

function _snapshot_s(subLP::AbstractConnectorLP)
    snapshot = get(subLP.numeric_state, :cut_solution_snapshot, nothing)
    return isnothing(snapshot) ? _point_s(subLP) : snapshot[:s]
end

function _snapshot_g(subLP::AbstractConnectorLP)
    # A repeated-cut fallback may temporarily increase g to certify that the
    # already-known cut is satisfied. Option A keeps the original g for the
    # complete subsequent optimality-cut construction, so that the cut does
    # not mix the fallback value with its coefficient calculations.
    if get(subLP.numeric_state, :accepted_numerically, false) &&
       haskey(subLP.numeric_state, :original_g)
        return subLP.numeric_state[:original_g]
    end
    if haskey(subLP.numeric_state, :g_override)
        return subLP.numeric_state[:g_override]
    end
    snapshot = get(subLP.numeric_state, :cut_solution_snapshot, nothing)
    return isnothing(snapshot) ? _point_g(subLP) : snapshot[:g]
end

function _snapshot_g_for_cut(subLP::AbstractConnectorLP)
    # Experimental mixed fallback: retain the rounded value for the cut
    # right-hand side, while allowing the bound coefficient xi to use the
    # original value.
    if haskey(subLP.numeric_state, :g_override)
        return subLP.numeric_state[:g_override]
    end
    snapshot = get(subLP.numeric_state, :cut_solution_snapshot, nothing)
    return isnothing(snapshot) ? _point_g(subLP) : snapshot[:g]
end

function _snapshot_k(subLP::AbstractConnectorLP)
    snapshot = get(subLP.numeric_state, :cut_solution_snapshot, nothing)
    return isnothing(snapshot) ? _point_k(subLP) : snapshot[:k]
end

function _pareto_row_scale(subLP::AbstractConnectorLP, current_obj::Real, g_obj_coef::Real)
    cssol = Float64(_point_s(subLP))
    cgsol = Float64(_point_g(subLP))
    kval_sum = sum(abs(Float64(_point_k(subLP)[a])) for a in subLP.A)
    return max(
        1.0,
        abs(cssol),
        abs(g_obj_coef * cgsol),
        kval_sum,
        abs(current_obj),
        abs(subLP.lower_bound_obj_contribution),
    )
end

function _pareto_band_tolerance(
    subLP::AbstractConnectorLP,
    current_obj::Real,
    g_obj_coef::Real,
    params::GBCparam,
)
    return max(0.0, Float64(params.pareto_band_tolerance))
end

function _mip_gap_tolerances(model::JuMP.Model)
    rel_gap = try
        Float64(get_optimizer_attribute(model, "MIPGap"))
    catch
        1e-4
    end
    abs_gap = try
        Float64(get_optimizer_attribute(model, "MIPGapAbs"))
    catch
        1e-10
    end
    return rel_gap, abs_gap
end

function _subsolver_gap_tolerances(sub_solver)
    model = try
        getproperty(sub_solver, :mip_model)
    catch
        nothing
    end

    if isnothing(model) || !(model isa JuMP.Model)
        return 1e-4, 1e-10
    end
    return _mip_gap_tolerances(model)
end

function _estimate_g_rounding_tolerance(
    subLP::AbstractConnectorLP,
    sub_solver::SubSolution,
)
    alpha = Float64(sub_solver.obj_second_level)
    iszero(alpha) && return 0.0, 0.0, 0.0

    sval = Float64(_point_s(subLP))
    gval = Float64(_point_g(subLP))
    kvals = _point_k(subLP)
    rhs = Float64(sub_solver.obj_first_level)
    opt_obj = Float64(sub_solver.obj_compare)

    row_scale = max(
        1.0,
        abs(sval),
        sum(abs(kvals[a]) for a in subLP.A),
        abs(alpha * gval),
        abs(rhs),
    )
    delta_g_connector = 1e-6 * row_scale / abs(alpha)

    rel_gap, abs_gap = _subsolver_gap_tolerances(subLP.sub_solver)
    sub_obj_scale = max(1.0, abs(opt_obj))
    delta_g_sub = max(abs_gap, rel_gap * sub_obj_scale) / abs(alpha)

    delta_g_total = max(delta_g_connector, delta_g_sub)
    return delta_g_connector, delta_g_sub, delta_g_total
end

function _required_g_value(
    subLP::AbstractConnectorLP,
    sub_solver::SubSolution,
)
    alpha = Float64(sub_solver.obj_second_level)
    iszero(alpha) && return Inf
    sval = Float64(_point_s(subLP))
    rhs = Float64(sub_solver.obj_first_level)
    ksum = sum(Float64(_point_k(subLP)[a]) for a in sub_solver.A_sub)
    return (sval - ksum - rhs) / alpha
end

function _duplicate_cut_warning_message(
    subLP::AbstractConnectorLP,
    csc::ConSubsolCut,
    sval::Real,
    opt_obj::Real,
    g_current::Real,
    g_required::Real,
    g_rounded::Real,
    delta_g_connector::Real,
    delta_g_sub::Real,
    delta_g_total::Real,
)
    resource_text = isempty(csc.res) ? "no resources" : join(string.(csc.res), ", ")
    return "JuBiC detected a potentially numerically unstable repeated cut while solving ConnectorLP $(name(subLP.sub_solver)). " *
           "The same cut for resource pattern [$(resource_text)] was generated again. " *
           "Current connector value: s=$(sval). Current follower value: $(opt_obj). " *
           "Current g=$(g_current), required g to satisfy the cut=$(g_required), numerically rounded g=$(g_rounded). " *
           "Estimated g tolerances: connector=$(delta_g_connector), subproblem=$(delta_g_sub), combined=$(delta_g_total). " *
           "Under these tolerances, JuBiC will not add the same cut again and treats the current connector solution as numerically optimal."
end

function _warn_cut_overlap!(
    subLP::AbstractConnectorLP,
    params::GBCparam,
    a,
    overlap_kind::AbstractString,
    overlap_value,
    kval,
)
    @warn "ConnectorLP $(name(subLP.sub_solver)) generated a GBC cut where the same resource appears in both the k-term and the $(overlap_kind)-term. JuBiC continues, but this indicates numerically delicate or unintuitive behavior and the resulting solution should be double-checked. Resource=$(a), $(overlap_kind)=$(overlap_value), k=$(kval)."
    return nothing
end

function _record_opt_cut_validation!(
    subLP::AbstractConnectorLP,
    params::GBCparam,
    incumbent_cut_value::Real,
    incumbent_reference_value::Real,
    cut_rhs::Real,
)
    if params.integer_obj
        cut_integer = round(Float64(incumbent_cut_value))
        expected_integer = round(Float64(incumbent_reference_value))
        cut_is_integer = abs(Float64(incumbent_cut_value) - cut_integer) <= 1e-8
        expected_is_integer = abs(Float64(incumbent_reference_value) - expected_integer) <= 1e-8
        if !(cut_is_integer && expected_is_integer && cut_integer == expected_integer)
            throw(NumericalIssueException(
                "ConnectorLP $(name(subLP.sub_solver)) generated an integer-object optimality cut that does not evaluate exactly at the incumbent x-solution. cut(x)=$(incumbent_cut_value), incumbent_reference=$(incumbent_reference_value), cut_rhs=$(cut_rhs), rounded_cut=$(cut_integer), rounded_reference=$(expected_integer).",
                "Terminate_Numerics",
            ))
        end
        return nothing
    end

    diff = Float64(incumbent_cut_value - incumbent_reference_value)
    tol = 1e-4
    if abs(diff) > tol
        @warn "ConnectorLP $(name(subLP.sub_solver)) generated an optimality cut that does not reproduce the incumbent reference value implied by the cut structure. cut(x)=$(incumbent_cut_value), incumbent_reference=$(incumbent_reference_value), cut_rhs=$(cut_rhs), diff=$(diff)."
        if haskey(params.stats.data, "NOptCutValidationWarnings")
            add_stat!(params.stats, "NOptCutValidationWarnings", 1)
        else
            new_stat!(params.stats, "NOptCutValidationWarnings", 1)
        end
        offenders = get!(params.stats.data, "OptCutValidationUsers", String[])
        if !(name(subLP.sub_solver) in offenders)
            push!(offenders, name(subLP.sub_solver))
        end
    end
    return nothing
end

function _integerized_nonnegative_coefficient(
    value::Real,
    params::GBCparam,
    subLP::AbstractConnectorLP,
    description::AbstractString,
)
    coefficient = Float64(value)
    integerized = params.integer_obj ? Float64(ceil(coefficient)) : coefficient
    if params.integer_obj && integerized != coefficient
        @debug "ConnectorLP $(name(subLP.sub_solver)) integerizes $(description): $(coefficient) -> $(integerized)."
    end
    return integerized
end

function _add_integerized_linking_term!(
    cut::JuMP.GenericAffExpr,
    coefficient::Real,
    variable::JuMP.VariableRef,
    params::GBCparam,
    subLP::AbstractConnectorLP,
    description::AbstractString,
)
    integerized = _integerized_nonnegative_coefficient(coefficient, params, subLP, description)
    JuMP.add_to_expression!(cut, -integerized, variable)
    return integerized
end

function _add_integerized_paired_term!(
    cut::JuMP.GenericAffExpr,
    coefficient::Real,
    variable::JuMP.VariableRef,
    params::GBCparam,
    subLP::AbstractConnectorLP,
    description::AbstractString,
)
    # Add q*(1-x) as a pair using one rounded q. This keeps the term exactly
    # zero when x=1, including after integerization.
    integerized = _integerized_nonnegative_coefficient(coefficient, params, subLP, description)
    JuMP.add_to_expression!(cut, -integerized)
    JuMP.add_to_expression!(cut, integerized, variable)
    return integerized
end

function _sanitize_nonnegative_opt_cut_coefficient(
    value::Real,
    coeff_name::AbstractString,
    subLP::AbstractConnectorLP;
    tol::Float64=1e-3,
)
    numeric_value = Float64(value)
    if numeric_value >= 0.0
        return numeric_value
    end
    if numeric_value >= -tol
        @debug "ConnectorLP $(name(subLP.sub_solver)) rounds the $(coeff_name) coefficient $(numeric_value) up to 0.0 within numerical tolerance $(tol)."
        return 0.0
    end
    throw(NumericalIssueException(
        "The $(coeff_name) coefficient $(numeric_value) used in ConnectorLP $(name(subLP.sub_solver)) is negative!",
        "Terminate_Numerics",
        Dict{String,Any}(
            "type" => "NegativeOptimalityCutCoefficient",
            "coefficient" => coeff_name,
            "value" => Float64(numeric_value),
            "connector" => name(subLP.sub_solver),
        ),
    ))
end

function _compute_opt_cut_bound_coefficient(subLP::AbstractConnectorLP, sval, optL2, gval, kvals, x_vals)
    bound_value = sval - optL2 * gval - subLP.lower_bound_obj_contribution
    for a in subLP.A
        if Float64(kvals[a]) > 0.0 && Float64(x_vals[a]) > 0.0
            @debug "ConnectorLP $(name(subLP.sub_solver)) detected k[$(a)]=$(kvals[a]) with x[$(a)]=$(x_vals[a]) > 0 while computing xi=$(bound_value). This indicates an edge case where the cut could potentially be strengthened further by exploiting the simultaneous activity of k and x on arc $(a)."
        end
    end
    @debug "ConnectorLP $(name(subLP.sub_solver)) uses bound coefficient xi=$(bound_value) with s=$(sval), optL2=$(optL2), g=$(gval), and lower_bound=$(subLP.lower_bound_obj_contribution)."
    try
        return _sanitize_nonnegative_opt_cut_coefficient(bound_value, "bound / xi", subLP)
    catch err
        if err isa NumericalIssueException
            err.context["s"] = Float64(sval)
            err.context["optL2"] = Float64(optL2)
            err.context["g"] = Float64(gval)
            err.context["lower_bound_obj_contribution"] = Float64(subLP.lower_bound_obj_contribution)
            err.context["xi"] = Float64(bound_value)
        end
        rethrow()
    end
end

function _compute_opt_cut_k_coefficients(
    subLP::AbstractConnectorLP,
    kvals,
    bound_value::Real,
    params::GBCparam,
)
    coeffs = Dict{Any,Float64}()
    for a in subLP.A
        raw_value = Float64(kvals[a])
        if params.trim_coeff
            raw_value = min(raw_value, Float64(bound_value))
        end
        coeffs[a] = _sanitize_nonnegative_opt_cut_coefficient(raw_value, "k[$(a)]", subLP)
    end
    return coeffs
end

function _compute_opt_cut_blc_g_coefficients(
    subLP::AbstractConnectorLP,
    cutcoeff_BlC,
    gval,
    bound_value::Real,
    params::GBCparam,
)
    coeffs = Dict{Any,Float64}()
    adjusted_g = _adjust_g(subLP, gval)
    for a in keys(cutcoeff_BlC)
        raw_value = adjusted_g * Float64(cutcoeff_BlC[a])
        if params.trim_coeff
            raw_value = min(raw_value, Float64(bound_value))
        end
        coeffs[a] = _sanitize_nonnegative_opt_cut_coefficient(raw_value, "g[$(a)]", subLP)
    end
    return coeffs
end

function _rounded_binary_y_values(subLP::AbstractConnectorLP, y_vals)
    rounded = Dict{Any,Float64}()
    nonbinary_steps = String[]
    for a in subLP.A
        raw = Float64(y_vals[a])
        if abs(raw) <= 1e-8
            rounded[a] = 0.0
        elseif abs(raw - 1.0) <= 1e-8
            rounded[a] = 1.0
        else
            rounded_value = min(max(Float64(ceil(raw)), 0.0), 1.0)
            rounded[a] = rounded_value
            push!(nonbinary_steps, "y[$(a)]=$(raw) -> $(rounded_value)")
        end
    end
    if !isempty(nonbinary_steps)
        @warn "ConnectorLP $(name(subLP.sub_solver)) received non-binary follower y-values when generating an optimality cut. JuBiC rounded these values for numerical stabilization: $(join(nonbinary_steps, "; "))."
    end
    return rounded
end

function _rounded_binary_x_values(subLP::AbstractConnectorLP, x_vals, params::GBCparam)
    if !params.integer_obj
        return x_vals
    end

    rounded = Dict{Any,Float64}()
    for a in subLP.A
        raw = Float64(x_vals[a])
        rounded[a] = min(max(Float64(round(raw)), 0.0), 1.0)
    end
    return rounded
end



_resource_value(y_vals::AbstractDict, a) = Float64(get(y_vals, a, 0.0))
_resource_value(y_vals, a) = Float64(y_vals[a])

"""
    genBenders_cut!(subLP::AbstractConnectorLP, link_vals::Dict{Tuple{Int64, Int64}, Float64}, params::GBCparam, time_limit)

Generate an general Benders (feasibility or optimality) cut.

# Arguments
- 'subLP::AbstractConnectorLP{T}': The LP that must be solved for the sub_problem. Note that the LP is modified during the solving process.
- 'link_vals::Dict{T, Float64}': The mapping of resource to values of the linking variables from the master.
- 'params::GBCparam': Parameters passed down from the main solver.
- 'time_limit': The time limit for this subroutine. If exceeded, throws a 'TimeoutException'.

# Returns

- 'feas::Bool': True iff we need a feasibility cut.
- 'cut': The left-hand (i.e., non-trivial) side of the cut.
- 'bigMcut': If big M coefficients for BlC were computed as subroutine, return the right-hand (i.e., non-trivial) side of the BlC. Otherwise, return 'nothing'. 
- 'pobj': The contribution of the cut to the objective for the current solution (0 if feasibility cut).
"""
function genBenders_cut!(subLP::AbstractConnectorLP{T}, link_vals::Dict{T,Float64}, params::GBCparam, time_limit) where T
    _reset_numeric_state!(subLP)
    subLP.numeric_state[:connector_phase] = "follower_solve"
    @debug "We now solve for the found optimal master solution the connector $(subLP)."

    foundfeas, optL2, optL2_risk, y_vals = solve_sub_for_x(subLP.sub_solver, link_vals, params, time_limit)
    if foundfeas
        # one value of c̄ and γ̄ for the objective, the row of p̄ and the cut
        optL2 = _round_integer_objective_if_close(optL2, params, name(subLP.sub_solver), "follower optimum c̄")
        optL2_risk = _round_integer_objective_if_close(optL2_risk, params, name(subLP.sub_solver), "leader value γ̄ of the follower optimum")
    end
    subLP.numeric_state[:connector_phase] = "standard_lp"
    # coefficients of k in the connector objective (right-hand sides of the resource rows of the primal)
    xcoef = Dict{T,Float64}(
        a => Float64(round(capacity_linking(subLP.sub_solver, a, params) * link_vals[a])) for a in subLP.A
    )

    # based if we found solution for current sub_problem, we need optimality or feasibility cut
    feas = !foundfeas  # a bit irreating, as we need feasibility cut iff sub is infeasible
    local cut, bigMcut, pobj
    try
        if feas
            # g = 0. If the subsolver prices with leader weight 0 (homogeneous rows), the cut
            # comes from an unbounded ray of the dual (ConnectorLP) or from phase 1 of the
            # primal (ConnectorLPPrimal). Otherwise, the connector is bounded by
            # `infinity_num` and priced with leader weight 1.
            homogeneous = supports_zero_leader_weight(subLP.sub_solver)
            _prepare_feasibility!(subLP, xcoef, params; homogeneous=homogeneous)
            @debug "Solving connector $(subLP) for feasibility cut generation (homogeneous=$(homogeneous))."
            iterate_subsolver(subLP, params, time_limit; phase="feasibility",
                leader_weight=homogeneous ? 0.0 : 1.0)
            _check_feasibility_certificate(subLP)
            cut = build_feas_cut(subLP)
            pobj = 0
            bigMcut = nothing
        else
            _prepare_optimality!(subLP, xcoef, optL2, optL2_risk, params)
            subLP.numeric_state[:y_vals] = y_vals   # resources of the follower optimum (core point phase)
            # Add the connector row (column) of the follower optimum p̄ before the first solve
            # (Algorithm 1, line 9 of the BLagC paper). It bounds the connector objective by γ_p̄.
            _add_follower_optimum_row!(subLP, optL2, optL2_risk, y_vals)

            @debug "Solving connector $(subLP) for optimality cut generation."
            time_iterate = iterate_subsolver(subLP, params, time_limit; phase="standard")
            time_limit_build_cut = time_limit - time_iterate
            pobj = _connector_objective_value(subLP, xcoef, optL2)

            if get(subLP.numeric_state, :accepted_numerically, false)
                @debug "Connector $(subLP) was accepted numerically after detecting a repeated cut. We skip adding the duplicate cut to the connector itself and now build the usual optimality cut using the numerically stabilized g-value."
            elseif _pareto_optimality_requested(params) && _needs_pareto_phase(subLP)
                # pareto optimality step for optimality cuts
                time_limit_pareto = time_limit - time_iterate
                pareto_snapshot = _connector_solution_snapshot(subLP)
                pareto_start = time()
                try
                    @debug "Start pareto-optimal Benders cut generation procedure for connector $(subLP) for optimality cut construction with remaining time limit $time_limit_pareto."
                    _pareto_phase!(subLP, xcoef, optL2, optL2_risk, params, time_limit_pareto)
                    _add_connector_time!(params.stats, _pareto_time_key(subLP), time() - pareto_start)
                    time_limit_build_cut = time_limit_pareto
                    pobj = _connector_objective_value(subLP, xcoef, optL2)
                catch err
                    err isa TimeoutException && rethrow()
                    _add_connector_time!(params.stats, _pareto_time_key(subLP), time() - pareto_start)
                    @warn "Pareto-optimal cut generation failed for connector $(subLP). JuBiC falls back to the pre-pareto connector solution and continues with the standard cut. Error: $(sprint(showerror, err))"
                    params.stats.data["Opt_status_override"] = "Numerics"
                    params.stats.data["GBCStatus"] = "Numerics"
                    subLP.numeric_state[:cut_solution_snapshot] = pareto_snapshot
                end
            end

            # build the usual optimality cut. In the numerical fallback path this uses
            # the original g-value after a numerically accepted repeated cut.
            cut, bigMcut = build_opt_cut(subLP, optL2, optL2_risk, y_vals, link_vals, params, time_limit_build_cut)
        end
    finally
        _finish_connector_solve!(subLP)
    end

    if !params.warmstart
        @debug "As requested cleaning up connector $(subLP) by removing all generated rows or columns."
        _clear_pool!(subLP)
    end
    _flush_model_updates!(subLP.lp)
    @debug "Finished solving connector $(subLP)."
    return feas, cut, bigMcut, pobj
end

############ Shared helpers of both connector types ############

_pareto_optimality_requested(params::GBCparam) = params.pareto != PARETO_NONE

_core_point_requested(params::GBCparam) = params.pareto == PARETO_CORE_POINT

"""
    _connector_objective_value(subLP, xcoef, optL2)

Connector objective `s - optL2 g - Σ_a xcoef[a] k_a` at the current dual point.
"""
function _connector_objective_value(subLP::AbstractConnectorLP, xcoef, optL2)
    point = _current_point(subLP)
    return point[:s] - Float64(optL2) * point[:g] - sum(xcoef[a] * point[:k][a] for a in subLP.A; init=0.0)
end

"""
    _pareto_weight(subLP, optL2_risk, params)

Weight M of g in the Pareto objective `Σ k + M g`: the range `γ_p̄ - ξ` of the follower's
contribution to the leader objective plus 0.1, rounded up for integer objectives.
"""
function _pareto_weight(subLP::AbstractConnectorLP, optL2_risk, params::GBCparam)
    M = max(Float64(optL2_risk) - Float64(subLP.lower_bound_obj_contribution), 0.0) + 0.1
    return params.integer_obj ? ceil(M) : M
end

"""
Objective `σ s - Σ_a kweights[a] k_a - gweight g` of the Pareto step (Magnanti–Wong): the value
of the optimality cut at a reference point, maximized among the connector solutions within
`pareto_band_tolerance` of the optimum. `box = true` bounds `k` in this step to keep the
restricted LP bounded.
"""
struct ParetoDirection
    sigma::Float64
    kweights::Dict{Any,Float64}
    gweight::Float64
    box::Bool
end

"""
    _pareto_direction(subLP, xcoef, optL2, optL2_risk, params) -> ParetoDirection

The reference point of the Pareto step. For a point `x°` with follower cost `c°`, the optimality
cut has the value

    (1 - G)(s - c̄ g) + G L - Σ_a u_a x°_a k_a - (c° - c̄) g,   G = Σ_{a: ȳ_a = 1} (1 - x°_a),

where `G` is the value of the cut's bound term `ξ Σ_{a: ȳ_a = 1} (1 - x_a)` (`ξ = s - c̄ g - L`)
and `u_a` the capacity of resource `a`.

- `PARETO_OPTIMALITY_ONLY` (heuristic): `u_a x°_a = 1 + u_a x̂_a`, `c° = c̄ + M`, without the bound
  term (`G = 0`). On the optimal band, this is `min Σ k + M g` (`_pareto_weight`); the point is
  outside `[0, 1]`.
- `PARETO_CORE_POINT` (Papadakos): `x°` the core point of the connector (`_core_point`) and
  `c° = c̄`; it needs the resources `ȳ` of the follower optimum.
"""
function _pareto_direction(subLP::AbstractConnectorLP, xcoef, optL2, optL2_risk, params::GBCparam)
    cbar = Float64(optL2)
    if _core_point_requested(params)
        core = _core_point(subLP)
        y_vals = subLP.numeric_state[:y_vals]
        G = sum((1.0 - core[a] for a in subLP.A if _resource_value(y_vals, a) > 1e-8); init=0.0)
        kw = Dict{Any,Float64}(a => capacity_linking(subLP.sub_solver, a, params) * core[a] for a in subLP.A)
        return ParetoDirection(1.0 - G, kw, (1.0 - G) * cbar, true)
    end
    M = _pareto_weight(subLP, optL2_risk, params)
    return ParetoDirection(1.0, Dict{Any,Float64}(a => 1.0 + Float64(xcoef[a]) for a in subLP.A), cbar + M, false)
end

"""
    _add_subsolution!(subLP, csc::ConSubsolCut)

Add the row (`ConnectorLP`) or column (`ConnectorLPPrimal`) of the follower solution `csc`
and store `csc` in the pool.
"""
function _add_subsolution! end

"""
    _add_follower_optimum_row!(subLP::AbstractConnectorLP, optL2, optL2_risk, y_vals)

Add the connector row `s - Σ_{a ∈ E_p̄} k_a - c_p̄ g <= γ_p̄` of the optimal follower
solution p̄ for the current master solution, unless the same row is already in the pool.
Resources, rounding and the duplicate check are the same as for rows found by pricing
(`separation!` and `iterate_subsolver`).
"""
function _add_follower_optimum_row!(subLP::AbstractConnectorLP, optL2, optL2_risk, y_vals)
    res = [a for a in subLP.A if _resource_value(y_vals, a) > 10e-4]
    # the same values as in the connector objective; otherwise the row does not bound the LP
    csc = ConSubsolCut(res, Float64(optL2), Float64(optL2_risk))
    if csc in subLP.my_subsolutions
        @debug "The connector row of the follower optimum for connector $(subLP) is already in the pool."
        return nothing
    end
    _add_subsolution!(subLP, csc)
    @debug "Added the follower optimum $(csc) to connector $(subLP)."
    return nothing
end

"""The statistic with the time of the separate Pareto phase of a connector (`CONNECTOR_PARETO_TIME_KEYS`)."""
_pareto_time_key(::AbstractConnectorLP) = "ConnectorLPTimeParetoDual"

"""
How the connectors of a GBC run select Pareto-optimal cuts (statistic `ConnectorParetoStep`):
`"none"`, `"hierarchical"` (dual connector with Gurobi and `PARETO_OPTIMALITY_ONLY`: a second
objective in the same LP solves, timed in `ConnectorLPTimeLP`), `"minimal cover"` (combinatorial
connector, not timed separately) or `"separate phase"` (timed in `ConnectorLPTimeParetoDual` or
`ConnectorLPTimeParetoPrimal`).
"""
function _connector_pareto_step(params::GBCparam)
    _pareto_optimality_requested(params) || return "none"
    params.connector == :combinatorial && return "minimal cover"
    params.connector == :dual && !_core_point_requested(params) && params.solver isa GurobiSolver && return "hierarchical"
    return "separate phase"
end

############ ConnectorLP (dual) ############

_supports_hierarchical(subLP::ConnectorLP, params::GBCparam) =
    params.solver isa GurobiSolver && unsafe_backend_is_gurobi(subLP.lp)

function unsafe_backend_is_gurobi(model::Model)
    return try
        JuMP.unsafe_backend(model) isa Gurobi.Optimizer
    catch
        # not attached yet: JuBiC builds connector LPs with Gurobi when the solver is Gurobi
        true
    end
end

function _clear_multiobjective!(lp::Model)
    if get(lp.ext, :jubic_multiobjective, false)
        MOI.set(lp, Gurobi.NumberOfObjectives(), 0)
        lp.ext[:jubic_multiobjective] = false
    end
    return nothing
end

function _prepare_optimality!(subLP::ConnectorLP, xcoef, optL2, optL2_risk, params::GBCparam)
    lp = subLP.lp
    obj = lp[:s] - Float64(optL2) * lp[:g] - sum(xcoef[a] * lp[:k][a] for a in subLP.A)
    subLP.numeric_state[:objective] = obj
    _clear_multiobjective!(lp)
    if _pareto_optimality_requested(params) && !_core_point_requested(params) && _supports_hierarchical(subLP, params)
        # Pareto-optimal cuts as a hierarchical objective: maximize the connector objective
        # first, then the cut value at the reference point on its optimal face (up to
        # pareto_band_tolerance). The core point needs a bound on k and its own phase.
        direction = _pareto_direction(subLP, xcoef, optL2, optL2_risk, params)
        @objective(lp, Max, [obj, _pareto_objective(subLP, direction)])
        MOI.set(lp, Gurobi.MultiObjectivePriority(1), 2)
        MOI.set(lp, Gurobi.MultiObjectivePriority(2), 1)
        MOI.set(lp, Gurobi.MultiObjectiveAttribute(1, "ObjNAbsTol"), max(0.0, Float64(params.pareto_band_tolerance)))
        MOI.set(lp, Gurobi.MultiObjectiveAttribute(1, "ObjNRelTol"), 0.0)
        lp.ext[:jubic_multiobjective] = true
        subLP.numeric_state[:hierarchical_pareto] = true
    else
        @objective(lp, Max, obj)
    end
    return nothing
end

_needs_pareto_phase(subLP::ConnectorLP) = !get(subLP.numeric_state, :hierarchical_pareto, false)

"""The Pareto objective `σ s - Σ_a w_a k_a - w_g g` of `direction` in the dual connector."""
_pareto_objective(subLP::ConnectorLP, d::ParetoDirection) =
    d.sigma * subLP.lp[:s] - sum(d.kweights[a] * subLP.lp[:k][a] for a in subLP.A; init=AffExpr(0.0)) - d.gweight * subLP.lp[:g]

function _pareto_phase!(subLP::ConnectorLP, xcoef, optL2, optL2_risk, params::GBCparam, time_limit)
    direction = _pareto_direction(subLP, xcoef, optL2, optL2_risk, params)
    return pareto_optimal_decomposition(subLP, subLP.numeric_state[:objective], direction, optL2_risk, params, time_limit)
end

function _prepare_feasibility!(subLP::ConnectorLP, xcoef, params::GBCparam; homogeneous::Bool)
    lp = subLP.lp
    _clear_multiobjective!(lp)
    obj = lp[:s] - sum(xcoef[a] * lp[:k][a] for a in subLP.A)
    subLP.numeric_state[:objective] = obj
    @objective(lp, Max, obj)
    subLP.numeric_state[:fix_g_constraint] = @constraint(lp, lp[:g] == 0)
    s_var = lp[:s]
    if homogeneous
        # the dual is unbounded; its ray gives the cut
        if has_upper_bound(s_var)
            subLP.numeric_state[:restore_s_bound] = upper_bound(s_var)
            delete_upper_bound(s_var)
        end
        subLP.numeric_state[:expect_ray] = true
    elseif !has_upper_bound(s_var)
        set_upper_bound(s_var, Float64(params.infinity_num))
        subLP.numeric_state[:temporary_s_bound] = true
    end
    return nothing
end

function _check_feasibility_certificate(subLP::ConnectorLP)
    point = _current_point(subLP)
    point[:s] > 0 || throw(NumericalIssueException(
        "The follower of connector $(subLP) is infeasible for the master solution, but the connector found no certificate (s=$(point[:s])).",
        "Terminate_Numerics",
    ))
    return nothing
end

function _finish_connector_solve!(subLP::ConnectorLP)
    lp = subLP.lp
    fix_g = get(subLP.numeric_state, :fix_g_constraint, nothing)
    if !isnothing(fix_g) && is_valid(lp, fix_g)
        delete(lp, fix_g)
    end
    if get(subLP.numeric_state, :temporary_s_bound, false) && has_upper_bound(lp[:s])
        delete_upper_bound(lp[:s])
    end
    if haskey(subLP.numeric_state, :restore_s_bound)
        set_upper_bound(lp[:s], subLP.numeric_state[:restore_s_bound])
    end
    for key in (:fix_g_constraint, :temporary_s_bound, :restore_s_bound, :expect_ray)
        delete!(subLP.numeric_state, key)
    end
    pareto_optimal_decomposition_cleanup(subLP)
    return nothing
end

function _add_subsolution!(subLP::ConnectorLP, csc::ConSubsolCut)
    lp = subLP.lp
    lhs = lp[:s] - sum(lp[:k][a] for a in csc.res; init=0) - csc.objL2 * lp[:g]
    c = @constraint(lp, lhs <= csc.objL1)
    push!(subLP.my_subsolutions, csc)
    return c
end

function _clear_pool!(subLP::ConnectorLP)
    for cref in all_constraints(subLP.lp; include_variable_in_set_constraints=false)
        delete(subLP.lp, cref)
    end
    empty!(subLP.my_subsolutions)
    return nothing
end

############ ConnectorLPPrimal ############

"""
    ConnectorLPPrimal(lp, A, link_vars, sub_solver, lower_bound, blc_cut_generator, g_round_digits)

Build the restricted Dantzig-Wolfe primal of the connector LP in the empty model `lp`.
"""
function ConnectorLPPrimal(lp::Model, A::Vector{T}, link_vars::Dict{T,VariableRef}, sub_solver::SubSolver,
                           lower_bound, blc_cut_generator, g_round_digits::Int) where T
    mu = @variable(lp, lower_bound=0.0, upper_bound=0.0, base_name="mu")
    w = @variable(lp, lower_bound=0.0, upper_bound=0.0, base_name="w")
    conv = @constraint(lp, w - mu == 1.0, base_name="conv")
    res = Dict{T,ConstraintRef}(a => @constraint(lp, 0.0 * mu <= 1.0, base_name="res[$(a)]") for a in A)
    cost = @constraint(lp, 0.0 * mu <= 0.0, base_name="cost")
    @objective(lp, Min, 0.0)
    return ConnectorLPPrimal{T}(lp, A, link_vars, sub_solver, lower_bound, blc_cut_generator,
        Vector{ConSubsolCut}(), g_round_digits, Dict{Symbol,Any}(),
        VariableRef[], conv, res, cost, mu, w)
end

const _PRIMAL_INFINITY = 1e100  # Gurobi treats right-hand sides of this size as infinite

function _primal_set_rhs!(P::ConnectorLPPrimal, conv_rhs, res_rhs, cost_rhs)
    set_normalized_rhs(P.conv, Float64(conv_rhs))
    for a in P.A
        set_normalized_rhs(P.res[a], Float64(res_rhs isa Number ? res_rhs : res_rhs[a]))
    end
    set_normalized_rhs(P.cost, Float64(cost_rhs))
    return nothing
end

function _primal_column_cost(P::ConnectorLPPrimal, csc::ConSubsolCut)
    return get(P.numeric_state, :primal_phase, :standard) == :phase1 ? 0.0 : Float64(csc.objL1)
end

function _primal_set_objective!(P::ConnectorLPPrimal)
    phase = get(P.numeric_state, :primal_phase, :standard)
    obj = AffExpr(0.0)
    for (f, csc) in zip(P.columns, P.my_subsolutions)
        add_to_expression!(obj, _primal_column_cost(P, csc), f)
    end
    if phase == :pareto
        add_to_expression!(obj, Float64(P.numeric_state[:pareto_mu_cost]), P.mu)
        B = get(P.numeric_state, :pareto_box_cost, nothing)
        if !isnothing(B)
            foreach(β -> add_to_expression!(obj, Float64(B), β), values(P.lp[:pareto_box]))
        end
    elseif phase == :phase1
        add_to_expression!(obj, 1.0, P.w)
    elseif phase == :phase1_bigM
        add_to_expression!(obj, Float64(P.numeric_state[:phase1_weight]), P.w)
    end
    @objective(P.lp, Min, obj)
    return nothing
end

function _primal_fix_auxiliary_columns!(P::ConnectorLPPrimal)
    set_upper_bound(P.mu, 0.0)
    set_upper_bound(P.w, 0.0)
    if haskey(object_dictionary(P.lp), :pareto_box)
        foreach(β -> set_upper_bound(β, 0.0), values(P.lp[:pareto_box]))
    end
    return nothing
end

function _prepare_optimality!(P::ConnectorLPPrimal, xcoef, optL2, optL2_risk, params::GBCparam)
    cbar = Float64(optL2)
    _primal_fix_auxiliary_columns!(P)
    _primal_set_rhs!(P, 1.0, xcoef, cbar)
    P.numeric_state[:xcoef] = xcoef
    P.numeric_state[:cbar] = cbar
    P.numeric_state[:primal_phase] = :standard
    _primal_set_objective!(P)
    return nothing
end

_needs_pareto_phase(P::ConnectorLPPrimal) = true
_pareto_time_key(::ConnectorLPPrimal) = "ConnectorLPTimeParetoPrimal"

"""
    _pareto_phase!(P::ConnectorLPPrimal, xcoef, optL2, optL2_risk, params, time_limit)

Pareto-optimal duals from the primal: the LP dual of the Pareto step of the dual connector,
`max σ s - Σ_a w_a k_a - w_g g` (`ParetoDirection`) over the optimal face
`s - x̄'k - c̄ g ≥ z* - tol`, in the form of Papadakos,

    min Σ_p γ_p f_p - (z* - tol) μ + B Σ_a β_a
    s.t. Σ_p f_p - μ = σ,  Σ_{p ∋ a} f_p - x̄_a μ - β_a ≤ w_a,  Σ_p c_p f_p - c̄ μ ≤ w_g,

in the same model (columns `mu` and, for `direction.box`, `β_a` for the bounds `k_a <= B`),
with the same column generation.
"""
function _pareto_phase!(P::ConnectorLPPrimal, xcoef, optL2, optL2_risk, params::GBCparam, time_limit)
    zstar = Float64(objective_value(P.lp))
    tol = max(0.0, Float64(params.pareto_band_tolerance))
    direction = _pareto_direction(P, xcoef, optL2, optL2_risk, params)
    cbar = P.numeric_state[:cbar]

    _primal_set_rhs!(P, direction.sigma, direction.kweights, direction.gweight)
    set_normalized_coefficient(P.conv, P.mu, -1.0)
    for a in P.A
        set_normalized_coefficient(P.res[a], P.mu, -Float64(xcoef[a]))
    end
    set_normalized_coefficient(P.cost, P.mu, -Float64(cbar))
    delete_upper_bound(P.mu)
    P.numeric_state[:primal_phase] = :pareto
    P.numeric_state[:pareto_mu_cost] = -(zstar - tol)
    P.numeric_state[:pareto_box_cost] = nothing
    if direction.box
        P.numeric_state[:pareto_box_cost] =
            max(_pareto_weight(P, optL2_risk, params), maximum(values(_point_k(P)); init=0.0))
        foreach(delete_upper_bound, values(_primal_box_columns!(P)))
    end
    _primal_set_objective!(P)

    if params.debbug_out
        write_to_file(P.lp, "$(params.output_folder_path)/conLP_ParetoInit_$(name(P.sub_solver)).$(params.file_format_output)")
    end
    return iterate_subsolver(P, params, time_limit; phase="pareto")
end

"""
The columns `β_a` (coefficient -1 in the resource row of `a`) whose cost `B` bounds `k_a <= B` in
the Pareto step; created on first use and fixed to zero otherwise.
"""
function _primal_box_columns!(P::ConnectorLPPrimal)
    haskey(object_dictionary(P.lp), :pareto_box) && return P.lp[:pareto_box]
    cols = Dict{Any,VariableRef}()
    for a in P.A
        β = @variable(P.lp, lower_bound = 0.0, upper_bound = 0.0, base_name = "beta[$(a)]")
        set_normalized_coefficient(P.res[a], β, -1.0)
        cols[a] = β
    end
    P.lp[:pareto_box] = cols
    return cols
end

function _prepare_feasibility!(P::ConnectorLPPrimal, xcoef, params::GBCparam; homogeneous::Bool)
    # g = 0: the cost row is dropped. Phase 1 with the artificial column w of the convexity row:
    # min w (homogeneous pricing) or min Σ γ f + infinity_num w (usual pricing).
    _primal_fix_auxiliary_columns!(P)
    _primal_set_rhs!(P, 1.0, xcoef, _PRIMAL_INFINITY)
    delete_upper_bound(P.w)
    P.numeric_state[:xcoef] = xcoef
    P.numeric_state[:primal_phase] = homogeneous ? :phase1 : :phase1_bigM
    P.numeric_state[:phase1_weight] = Float64(params.infinity_num)
    _primal_set_objective!(P)
    return nothing
end

function _check_feasibility_certificate(P::ConnectorLPPrimal)
    wval = Float64(value(P.w))
    point = _current_point(P)
    if wval <= 1e-6 || point[:s] <= 0
        throw(NumericalIssueException(
            "The follower of connector $(P) is infeasible for the master solution, but phase 1 of the primal connector found a feasible combination (w=$(wval), s=$(point[:s])).",
            "Terminate_Numerics",
        ))
    end
    return nothing
end

function _finish_connector_solve!(P::ConnectorLPPrimal)
    _primal_fix_auxiliary_columns!(P)
    P.numeric_state[:primal_phase] = :standard
    return nothing
end

function _add_subsolution!(P::ConnectorLPPrimal, csc::ConSubsolCut)
    f = @variable(P.lp, lower_bound=0.0, base_name="f[$(length(P.columns) + 1)]")
    set_normalized_coefficient(P.conv, f, 1.0)
    for a in csc.res
        haskey(P.res, a) && set_normalized_coefficient(P.res[a], f, 1.0)
    end
    set_normalized_coefficient(P.cost, f, Float64(csc.objL2))
    push!(P.columns, f)
    push!(P.my_subsolutions, csc)
    set_objective_coefficient(P.lp, f, _primal_column_cost(P, csc))
    return f
end

function _clear_pool!(P::ConnectorLPPrimal)
    delete(P.lp, P.columns)
    empty!(P.columns)
    empty!(P.my_subsolutions)
    return nothing
end

function check_solution_status_LP(P::ConnectorLPPrimal)
    status = termination_status(P.lp)
    if status == MOI.TIME_LIMIT
        throw(TimeoutException("We hit the time limit while solving the primal connector of user $(name(P))"))
    end
    if status != MOI.OPTIMAL || !has_duals(P.lp)
        phase = get(P.numeric_state, :connector_phase, "unknown")
        throw(NumericalIssueException(
            "The primal connector $(name(P)) terminated with status $(status) (duals available: $(has_duals(P.lp))) during phase=$(phase).",
            "Terminate_Numerics",
            Dict{String,Any}("type" => "UnexpectedConnectorLPStatus", "connector" => name(P), "solver_status" => string(status)),
        ))
    end
    return nothing
end


"""
    build_opt_cut(subLP::AbstractConnectorLP, optL2, y_vals, x_vals, params::GBCparam, timelimit)

# Arguments
- 'subLP::AbstractConnectorLP{T}': The LP that must be solved for the sub_problem. Note that the LP is modified during the solving process.
- 'optL2': The value of optimal L2 solution.
- 'optL2_risk': The value of the optimal L2 solution evaluated with L1 objective.
- 'y_vals': The values of the optimal L2 solution for the current master solution. 
- 'x_vals': The current master solution.
- 'params::GBCparam': Parameters passed down from the main solver.
- 'time_limit': The time limit for this subroutine. If exceeded, throws a 'TimeoutException'.

# Returns

- 'cut': The left-hand (i.e., non-trivial) side of the BlC constraint.
- 'bigMcut': If big M coefficients of BlC were computed, return here the right-hand (i.e., non trivial) side of BlC constraint. Otherwise, return 'nothing'
"""
function build_opt_cut(subLP::AbstractConnectorLP, optL2, optL2_risk, y_vals, x_vals, params::GBCparam, timelimit)
    master_vars = subLP.link_vars
    bigMcut = nothing
    rounded_x_vals = _rounded_binary_x_values(subLP, x_vals, params)
    cut_optL2 = _round_integer_objective_if_close(
        optL2,
        params,
        name(subLP.sub_solver),
        "optimality-cut follower objective optL2",
    )

    # g term of the cut
    gval = _snapshot_g_for_cut(subLP)

    # s term of the cut
    sval = _snapshot_s(subLP)
    cut_rhs = _adjust_optcut_constant(sval - cut_optL2 * gval, optL2_risk, subLP, params)
    # Keep the cut as an affine expression from the first assembled term so
    # integerized coefficients are added locally and transparently.
    cut = JuMP.AffExpr(Float64(cut_rhs))
    incumbent_cut_value = Float64(cut_rhs)
    incumbent_reference_value = Float64(cut_rhs)

    kvals = _snapshot_k(subLP)
    bound_gval = if get(subLP.numeric_state, :original_g_for_bound, false) &&
                    haskey(subLP.numeric_state, :original_g)
        subLP.numeric_state[:original_g]
    else
        gval
    end
    if bound_gval != gval
        @debug "ConnectorLP $(name(subLP.sub_solver)) uses original g=$(bound_gval) only for xi bound generation and rounded g=$(gval) for the cut."
    end
    bound_value = _compute_opt_cut_bound_coefficient(subLP, sval, cut_optL2, bound_gval, kvals, x_vals)
    k_coeffs = _compute_opt_cut_k_coefficients(subLP, kvals, bound_value, params)
    integerized_k_coeffs = Dict{Any,Float64}()
    for a in subLP.A
        integerized_k = _add_integerized_linking_term!(
            cut,
            k_coeffs[a],
            master_vars[a],
            params,
            subLP,
            "k[$(a)]",
        )
        integerized_k_coeffs[a] = integerized_k
        incumbent_cut_value -= integerized_k * rounded_x_vals[a]
        incumbent_reference_value -= integerized_k * rounded_x_vals[a]
    end

    @debug "ConnectorLP $(name(subLP.sub_solver)) uses assembled k-coefficients $(integerized_k_coeffs) (raw values $(k_coeffs)) and base g-coefficient xi=$(bound_value)."

    ## generate cut from bound or by solving Lagrangian dual for BlC
    blc_subroutine = params.bigMwithLC && gval > 0 
    if blc_subroutine
        @debug "The conditions are met s.t. we generate a BlC for obtaining better big M coef. It is g=$gval "
        # If g=0, investing computational efford into generating a Lagrangian cut is just waste of computational ressources
        # solve subroutine approximating 
        synchronize_blc(subLP, subLP.blc_cut_generator)  # update ConnectorLP_BlC s.t. we preserve the subsolver solutions we found till now
        blc_cut, _, cutcoeff_BlC = genBenderslike_cut!(subLP.blc_cut_generator, x_vals, params, timelimit)  # if we get a timeout error, we just let it through
        
        # build GBC cut, i.e., Bilevel Lagrangian cut, coefficients for theta terms
        @debug "The big M values computed from Lagrangian dual now used in BlC are: $cutcoeff_BlC and optL2 * gval=$(ceil(Int, cut_optL2 * gval))"
        blc_g_coeffs = _compute_opt_cut_blc_g_coefficients(subLP, cutcoeff_BlC, gval, bound_value, params)
        for a in keys(blc_g_coeffs) 
            raw_coef = blc_g_coeffs[a]
            # we do not multiply the big M with yvals as there can exist multiple equivalent solutions of L2 with same objective, leeding to different BlC 
            integerized_coef = _add_integerized_paired_term!(
                cut,
                raw_coef,
                master_vars[a],
                params,
                subLP,
                "BlC g[$(a)]",
            )
            incumbent_cut_value -= integerized_coef * (1 - rounded_x_vals[a])
        end
        add_stat!(params.stats, "NBigMlagCuts", 1)

        # Overlap between k and BlC-based big-M coefficients can occur on
        # numerically delicate instances. We continue, but flag the run.
        for a in subLP.A
            blc_coef = get(cutcoeff_BlC, a, 0.0)
            if kvals[a] > 0 && blc_coef > 0
                _warn_cut_overlap!(subLP, params, a, "blc_coef", blc_coef, kvals[a])
            end
        end

        # generate bigMcut
        bigMcut = blc_cut
    else
        if gval > 0
            rounded_y_vals = _rounded_binary_y_values(subLP, y_vals)
            integerized_xi = Dict{Any,Float64}()
            for a in subLP.A
                if rounded_y_vals[a] > 0
                    raw_xi = bound_value * rounded_y_vals[a]
                    integerized_xi[a] = _add_integerized_paired_term!(
                        cut,
                        raw_xi,
                        master_vars[a],
                        params,
                        subLP,
                        "xi[$(a)]",
                    )
                    incumbent_cut_value -= integerized_xi[a] * (1 - rounded_x_vals[a])
                end
            end
            @debug "ConnectorLP $(name(subLP.sub_solver)) uses assembled xi-coefficients $(integerized_xi) (base xi=$(bound_value))."

            # Overlap between k and the y-pattern can occur on numerically
            # delicate instances. We continue, but flag the run.
            for a in subLP.A
                if kvals[a] > 0 && rounded_y_vals[a] > 0
                    _warn_cut_overlap!(subLP, params, a, "y", rounded_y_vals[a], kvals[a])
                end
            end
        else
            @debug "ConnectorLP $(name(subLP.sub_solver)) omits g-based optimality-cut coefficients because g=0."
        end
    end

    _record_opt_cut_validation!(subLP, params, incumbent_cut_value, incumbent_reference_value, cut_rhs)

    
    # update gbc solver with cuts generated by connectorLP_BlC. We need to do it at the end as we otherwise would need to reoptimize our model
    if blc_subroutine
        synchronize_gbc(subLP.blc_cut_generator, subLP)  # update this ConnectorLP s.t. we preserve the subsolver solutions we found till now

        # if debug mode, print again adjusted LP to file
        if params.debbug_out
            write_to_file(
                subLP.lp,
                "$(params.output_folder_path)/conLP_$(name(subLP.sub_solver)).$(params.file_format_output)",
            )
        end
    end
    _reset_numeric_state!(subLP)
    return cut, bigMcut
end

function build_feas_cut(subLP::AbstractConnectorLP)
    master_vars = subLP.link_vars
    sval = _snapshot_s(subLP)
    kvals = _snapshot_k(subLP)
    fcut = sum(
        (kvals[a] / sval > 0.9 ? 1.0 : kvals[a] / sval) * master_vars[a]
        for a in subLP.A
    )
    return fcut
end

"""
    check_solution_status_LP(lp::JuMP.Model)

Check if our connector LP model terminated with an optimal solution
"""
function check_solution_status_LP(me::ConnectorLP)
    status = termination_status(me.lp)
    me.numeric_state[:ray] = false
    if status == MOI.TIME_LIMIT
        @debug "We hit the time limit while solving the ConnectorLP of user $(name(me))"
        throw(TimeoutException( "We hit the time limit while ConnectorLP of user $(name(me))" ))
    end

    if get(me.numeric_state, :expect_ray, false)
        # feasibility cut with homogeneous pricing: the restricted dual is unbounded
        if status == MOI.DUAL_INFEASIBLE && primal_status(me.lp) == MOI.INFEASIBILITY_CERTIFICATE
            me.numeric_state[:ray] = true
            return nothing
        end
        throw(NumericalIssueException(
            "ConnectorLP $(name(me)) should be unbounded for a feasibility cut, but terminated with status $(status) and primal status $(primal_status(me.lp)).",
            "Terminate_Numerics",
            Dict{String,Any}("type" => "MissingConnectorRay", "connector" => name(me), "solver_status" => string(status)),
        ))
    end


    if status == MOI.INFEASIBLE
        # ConnectorLP is solved from threaded GBC callback workers. Avoid
        # constructing and copying a temporary IIS model here, since it can be
        # finalized while the callback is still active.
        phase = get(me.numeric_state, :connector_phase, "unknown")
        iteration = get(me.numeric_state, :connector_iteration, missing)
        @error "The ConnectorLP $(name(me)) is infeasible during phase=$(phase), iteration=$(iteration). IIS computation is disabled during threaded separation; this most likely indicates a numerical issue."
        throw(NumericalIssueException(
            "ConnectorLP $(name(me)) was infeasible during phase=$(phase), iteration=$(iteration). IIS computation was skipped during threaded separation; stopping solution process because this most likely indicates a numerical issue.",
            "Terminate_Numerics",
            Dict{String,Any}(
                "type" => "InfeasibleConnectorLP",
                "connector" => name(me),
                "phase" => phase,
                "iteration" => iteration,
            ),
        ))
    elseif status == MOI.DUAL_INFEASIBLE
        throw(NumericalIssueException(
            "The ConnectorLP $(name(me)) was unbounded what violates the way we handle its. Because we add significantly large bounds, we avoid unboundnes; so, this should not have happended.",
            "Terminate_Numerics",
            Dict{String,Any}("type" => "UnboundedConnectorLP", "connector" => name(me)),
        ))
    end

    if !(status == MOI.OPTIMAL)
        throw(NumericalIssueException(
            "ConnectorLP $(name(me)) could not be solver to optimality but terminated with status $(status). Connot continue as this is undefined behavior.",
            "Terminate_Numerics",
            Dict{String,Any}("type" => "UnexpectedConnectorLPStatus", "connector" => name(me), "solver_status" => string(status)),
        ))
    end
end

function _duplicate_connector_cut_error(
    subLP::AbstractConnectorLP,
    csc::ConSubsolCut,
    sval::Real,
    opt_obj::Real,
    tolerance::Real,
)
    target = opt_obj + tolerance
    resource_text = isempty(csc.res) ? "no resources" : join(string.(csc.res), ", ")
    return NumericalIssueException(
        "JuBiC detected a possible numerical issue while solving ConnectorLP $(name(subLP.sub_solver)). " *
        "The same cut for resource pattern [$(resource_text)] was generated again even though it was already added earlier. " *
        "The current connector-LP value is s=$(sval), while the follower still certifies a value of $(opt_obj). " *
        "To avoid cycling on numerically unstable cuts, JuBiC stops here. " *
        "For this cut to be considered non-violated, the connector-LP would need to bring s below approximately $(target) (using tolerance $(tolerance)).",
        "Terminate_Numerics",
    )
end


function _write_connector_to_file(subLP::AbstractConnectorLP, path)
    try
        write_to_file(subLP.lp, path)
    catch err
        # e.g. the hierarchical (vector) objective of the Pareto step has no LP/MPS format
        @debug "Could not write connector $(subLP) to $(path): $(sprint(showerror, err))"
    end
    return nothing
end


"""
    iterate_subsolver(subLP::AbstractConnectorLP, params::GBCparam, time_limit; phase, leader_weight = 1.0)

Solve the LP by a separation procedure, pricing with `separation!(…, leader_weight, …)`.
Uses an iterative while loop in the implementation, avoiding stack overflow exceptions compared to this function recursive version.

In case the separation takes longer that the set time limit, throw an exception. 

# Return
    The time it required to execute this function
"""
function iterate_subsolver(subLP::AbstractConnectorLP, params::GBCparam, time_limit; phase::AbstractString="standard", leader_weight::Float64=1.0)
    # leader_weight = 0: pricing of the homogeneous rows (ray or phase 1 of a feasibility cut)
    homogeneous = iszero(leader_weight)
    # This part of the solver can run into nasty iteration loops.  Use a
    # deadline local to this call; the caller supplies the remaining global
    # GBC time, so repeated master callbacks cannot reset the full run limit.
    start_time = time()
    deadline = start_time + max(0.0, Float64(time_limit))
    if deadline <= time()
        throw(TimeoutException("We reached the time limit before solving ConnectorLP $(name(subLP.sub_solver))."))
    end

    if !haskey(params.stats.data, "ConnectorLPIterations")
        new_stat!(params.stats, "ConnectorLPIterations", 0)
    end
    _ensure_connector_time_stats!(params.stats)

    violated_cut = true # true as long as violated constraint could exist in LP
    while violated_cut
        add_stat!(params.stats, "ConnectorLPIterations", 1)
        subLP.numeric_state[:connector_phase] = "$(phase)_lp_solve"
        subLP.numeric_state[:connector_iteration] = get(params.stats.data, "ConnectorLPIterations", 0)
        remaining_time = deadline - time()
        if remaining_time <= 0
            throw(TimeoutException("We reached the time limit before resolving ConnectorLP $(name(subLP.sub_solver))."))
        end
        # solve the sub_problem iteratively (but first debbug output)
        if params.debbug_out
            _write_connector_to_file(subLP, "$(params.output_folder_path)/conLP_$(name(subLP.sub_solver)).$(params.file_format_output)")
        end

        # first, solve the LP
        #@debug subLP.lp # this debug output is not helpfull
        set_time_limit_sec(subLP.lp, remaining_time)
        lp_time = @elapsed optimize!(subLP.lp) # Assumption: Solving the LP consumes neglectable time
        # LP and pricing work performed during Pareto refinement is included
        # in the Pareto wall-clock component and must not be counted again.
        phase == "pareto" || _add_connector_time!(params.stats, "ConnectorLPTimeLP", lp_time)
        check_solution_status_LP(subLP)
        _store_point!(subLP)

        # solve sub_problem for found solution
        sval_point = _point_s(subLP)
        gval_point = _point_g(subLP)
        kvals = _point_k(subLP)
        @debug "The found connector point is s=$(sval_point), g=$(gval_point), and non-zero k=$(Dict(key => k for (key, k) in kvals if k != 0)). "
        subLP.numeric_state[:connector_phase] = "$(phase)_pricing"
        pricing_time = @elapsed begin
            remaining_time = deadline - time()
            remaining_time <= 0 && throw(TimeoutException("We reached the time limit before pricing ConnectorLP $(name(subLP.sub_solver))."))
            sub_solver = separation!(
                subLP.sub_solver,
                sval_point,
                gval_point,
                leader_weight,
                kvals,
                params,
                remaining_time
            )
            subLP.numeric_state[:last_sub_solver_solution] = sub_solver
        end
        phase == "pareto" || _add_connector_time!(params.stats, "ConnectorLPTimePricing", pricing_time)
        sub_solver = subLP.numeric_state[:last_sub_solver_solution]
        delete!(subLP.numeric_state, :last_sub_solver_solution)

        # if we found a violated constraint, add it and resolve
        if sub_solver.vio
            # add constraints
            subLP.numeric_state[:connector_phase] = "$(phase)_add_subsolver_cut"
            @debug "For connector $(name(subLP.sub_solver)), we found a sub_problem solution that violates current LP solution and uses resources $(sub_solver.A_sub)."
            csc = ConSubsolCut(sub_solver.A_sub, sub_solver.obj_second_level, sub_solver.obj_first_level)
            if csc in subLP.my_subsolutions && homogeneous
                err = _duplicate_connector_cut_error(subLP, csc, sval_point, sub_solver.obj_compare, 10e-4)
                @error err.message
                throw(err)
            elseif csc in subLP.my_subsolutions
                sval = sval_point
                opt_obj = sub_solver.obj_compare
                g_current = gval_point
                delta_g_connector, delta_g_sub, delta_g_total = _estimate_g_rounding_tolerance(subLP, sub_solver)
                g_required = _required_g_value(subLP, sub_solver)
                g_rounded = g_current + delta_g_total

                if g_rounded >= g_required
                    warning_msg = _duplicate_cut_warning_message(
                        subLP,
                        csc,
                        sval,
                        opt_obj,
                        g_current,
                        g_required,
                        g_rounded,
                        delta_g_connector,
                        delta_g_sub,
                        delta_g_total,
                    )
                    @warn warning_msg
                    subLP.numeric_state[:accepted_numerically] = true
                    subLP.numeric_state[:original_g] = g_current
                    subLP.numeric_state[:g_override] = g_rounded
                    subLP.numeric_state[:original_g_for_bound] = true
                    params.stats.data["Opt_status_override"] = "Numerics"
                    params.stats.data["GBCStatus"] = "Numerics"
                    violated_cut = false
                    continue
                else
                    tolerance = 10e-4
                    err = _duplicate_connector_cut_error(subLP, csc, sval, opt_obj, tolerance)
                    @error err.message
                    throw(err)
                end
            end
            c = _add_subsolution!(subLP, csc)
            @debug "We added the violated row/column $(c) for connector $(name(subLP.sub_solver)). Continue separation."

            # check for time limit
            if deadline < time()
                @error "We reached the time limit when solving ConnectorLP $(name(subLP.sub_solver)). Terminating cut generation process."
                throw(TimeoutException("We reached the time limit when solving ConnectorLP $(name(subLP.sub_solver)). Terminating GBC solution procedure."))
            end

            # resolve
            violated_cut = true
        else
            # no violated constraint many more
            violated_cut = false
        end
    end

    return time() - start_time # return how long the process took
end


"""
    iterate_subsolver_recursive(subLP::AbstractConnectorLP, params::GBCparam)

@Deprecated !

    Solves the current version of the LP using a recursive call of this function. 
Compared to the non-recursive 'iterate_subsolver' version of this function, it should be in my understanding of Julia.
However, it can easily lead to an 'StackOverflowError' if multiple constraints need to be added within one iteration. 
Therefore, this function DEPRECATED and should be avoided. 
"""
function iterate_subsolver_recursive(subLP::ConnectorLP, params::GBCparam)
    # solve the sub_problem iteratively (but first debbug output)
    if params.debbug_out
        write_to_file(
            subLP.lp,
            "$(params.output_folder_path)/conLP_$(name(subLP.sub_solver)).$(params.file_format_output)",
        )
    end

    # first, solve the LP
    #@debug subLP.lp # this debug output is not helpfull
    optimize!(subLP.lp)
    check_solution_status_LP(subLP)

    # solve sub_problem for found solution
    kvals = Dict(a => value(subLP.lp[:k][a]) for a in subLP.A)
    @debug "The found sub_problem ConnectorLP solution is s=$(value(subLP.lp[:s])), g=$(value(subLP.lp[:g])), and k=$(kvals)"
    sub_solver = separation!(
        subLP.sub_solver,
        value(subLP.lp[:s]),
        value(subLP.lp[:g]),
        1.0,
        kvals,
        params,
        Inf
    )

    # if we found a violated constraint, add it and resolve
    if sub_solver.vio
        # add constraints
        @debug "For connector $(name(subLP.sub_solver)), we found a sub_problem solution that violates current LP solution and uses resources $(sub_solver.A_sub)."
        new_const_left =
            subLP.lp[:s] - sum(subLP.lp[:k][a] for a in sub_solver.A_sub; init=0) -
            sub_solver.obj_second_level * subLP.lp[:g]
        c = @constraint(subLP.lp, new_const_left <= sub_solver.obj_first_level)
        @debug "We added an violated constraint $(c) for connector $(name(subLP.sub_solver)). Continue separation."

        # resolve
        iterate_subsolver_recursive(subLP, params)
    end
end



"""
    pareto_optimal_decomposition(subLP::ConnectorLP, lp_obj, direction::ParetoDirection, optL2_risk, params, time_limit)

Pareto step of the dual connector after `iterate_subsolver` (Magnanti–Wong): keep the connector
objective `lp_obj` within `pareto_band_tolerance` of its optimum and maximize the Pareto objective
of `direction` (see `_pareto_direction`), again with pricing. With `direction.box`, the bounds
`k_a <= B` (B at least the current k and `_pareto_weight`) keep the restricted LP bounded.
Throws a `TimeoutException` at the time limit.
"""
function pareto_optimal_decomposition(subLP::ConnectorLP, lp_obj, direction::ParetoDirection, optL2_risk,
                                      params::GBCparam, time_limit)
    lp = subLP.lp
    current_obj = objective_value(lp)
    tol = _pareto_band_tolerance(subLP, current_obj, 0.0, params)
    if direction.box
        B = max(_pareto_weight(subLP, optL2_risk, params), maximum(values(_point_k(subLP)); init=0.0))
        lp[:pBd_core_k] = [@constraint(lp, lp[:k][a] <= B) for a in subLP.A]
    end
    @objective(lp, Max, _pareto_objective(subLP, direction))
    @constraint(lp, pBd_const_lb, lp_obj >= current_obj - tol)
    @constraint(lp, pBd_const_ub, lp_obj <= current_obj + tol)
    @debug "Pareto band for connector $(name(subLP.sub_solver)) fixes the original objective within +/-$(tol) around $(current_obj)."
    if params.debbug_out
        write_to_file(lp, "$(params.output_folder_path)/conLP_ParetoInit_$(name(subLP.sub_solver)).$(params.file_format_output)")
    end
    iterate_subsolver(subLP, params, time_limit; phase="pareto")
end

function pareto_optimal_decomposition_cleanup(subLP::ConnectorLP)
    # do the cleanup required for pareto-optimal Benders cuts
    if haskey(object_dictionary(subLP.lp), :pBd_core_k)
        delete(subLP.lp, subLP.lp[:pBd_core_k])
        unregister(subLP.lp, :pBd_core_k)
    end
    if haskey(object_dictionary(subLP.lp), :pBd_const_lb)
        delete(subLP.lp, subLP.lp[:pBd_const_lb])
        unregister(subLP.lp, :pBd_const_lb)
    end
    if haskey(object_dictionary(subLP.lp), :pBd_const_ub)
        delete(subLP.lp, subLP.lp[:pBd_const_ub])
        unregister(subLP.lp, :pBd_const_ub)
    end
    if haskey(object_dictionary(subLP.lp), :pBd_const)
        delete(subLP.lp, subLP.lp[:pBd_const])
        unregister(subLP.lp, :pBd_const)
    end
    # no need to set new obj. This will happend when new master solution passed for next run
end

"""
    synchronize_blc(con::AbstractConnectorLP{T}, con_blc::ConnectorLP_BlC{T}) where T

Synchronize the subsolver solutions and constraints from ConnectorLP to its BlC counterpart. 
"""
function synchronize_blc(con::AbstractConnectorLP{T}, con_blc::ConnectorLP_BlC{T}) where T
    return #TODO: We solve very different Lagrangian subproblems. Transferring one solution to another is not straightforward. However, we leave the function to give room a possible extension in the future.
    """
    for scs in con.my_subsolutions
        if !(scs in con_blc.my_subsolutions_blc)
            # add solution to list 
            #push!(con_blc.my_subsolutions_blc, scs)

            add_cut_from_scs_blc(con_blc, scs; synchro=true)
            @debug "Added solution $scs and corresponding constraint from ConnectorLP to its BlC counterpart."
        end
    end
    """
end


"""
    synchronize_gbc(con_blc::ConnectorLP_BlC{T}, con::AbstractConnectorLP{T}) where T
    
Synchronize the subsolver solutions and constraints from ConnectorLP to its BlC counterpart. 
"""
function synchronize_gbc(con_blc::ConnectorLP_BlC{T}, con::AbstractConnectorLP{T}) where T 
    return # TODO: We solve very different Lagrangian subproblems. Transferring one solution to another is not straightforward. However, we leave the function to give room a possible extension in the future.
    """
    throw(ErrorException("Does not work after rework of BlC"))
    for scs in con_blc.my_subsolutions_blc
        if !(scs in con.my_subsolutions)
            # add solution to list 
            push!(con.my_subsolutions, scs)

            # add constraint
            new_const_left =
                con.lp[:s] - sum(con.lp[:k][a] for a in scs.res; init=0) - scs.objL2 * con.lp[:g]
            @constraint(con.lp, new_const_left <= scs.objL1, base_name="synchro")
            
            @debug "Added solution $scs and corresponding constraint from ConnectorLP_BlC to its GBC counterpart."
        end
    end
    """
end


"""
    _adjust_g(subLP::AbstractConnectorLP, g_value)

Round value of g to avoid numeric trouble. Only intended use case is to round 'g_value' before multiplying it with other coef of x-variables from master. 
This should ensure higher numric stability while preserving correctness of cut.
"""
function _adjust_g(subLP::AbstractConnectorLP, g_value)
    return ceil(g_value, digits=subLP.g_round_digits) 
end


"""
    _adjust_optcut_constant(constvalue, optL2_risk, subLP::AbstractConnectorLP, params::GBCparam)

Numerically savely adjust the constant term of the GBC optimality cut.  
"""
function _adjust_optcut_constant(constvalue, optL2_risk, subLP::AbstractConnectorLP, params::GBCparam)
    num_tol = 10e-2  # TODO_: Again, hard coded numerics
    if params.integer_obj
        rounded_constvalue = round(Float64(constvalue))
        rounded_optL2_risk = round(Float64(optL2_risk))
        if rounded_constvalue == rounded_optL2_risk
            @debug "Set constant term of GBC to rounded integer value $(rounded_constvalue)"
            return rounded_constvalue
        end
        @debug "In GBCSolver $(name(subLP)), the next cut to be generated has constant term $(constvalue) but the current solution should have value $(optL2_risk).
            After rounding, the constant term is $(rounded_constvalue) while the supplied current solution value rounds to $(rounded_optL2_risk).
            This can occur if there are multiple solutions with the same L2 objective, but the subsolver chooses one with a non-minimal objective value according to the L1 objective.
            Since we cannot guess the correct value for the cut constant, we keep the rounded constant term."
        return rounded_constvalue
    end

    target_rhs = optL2_risk
    if !(constvalue >= target_rhs - num_tol && constvalue <= target_rhs + num_tol)
        @debug "In GBCSolver $(name(subLP)), the next cut to be generated has constant term $(constvalue) but the current solution should have value $(optL2_risk).
            This can occur if there are multiple solutions with the same L2 objective, but the subsolver chooses one with a non-minimal objective value according to the L1 objective.
            Since we cannot guess the correct value for the cut constant, we omit rounding here."
        return constvalue
    end
    @debug "Set constant term of GBC to $(target_rhs)"
    return target_rhs
end


Base.show(io::IO, conLP::AbstractConnectorLP) = print(io, "$(nameof(typeof(conLP)))_$(name(conLP.sub_solver))")
