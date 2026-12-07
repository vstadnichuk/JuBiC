# Reading and writing JuBiCModels in the BOBILib / MibS file format (MPS + AUX).

const _COMPLEMENT_SUFFIX = "_compl"
const _COPY_SUFFIX = "_copy"

_is_binary_bound(b::VariableBound) =
    b.is_binary || (b.is_integer && something(b.lower_bound, 0.0) == 0.0 && b.upper_bound == 1.0)

function _new_variable!(level, name::String, b::VariableBound)
    if _is_binary_bound(b)
        return @variable(level, base_name = name, binary = true)
    end
    lb = something(b.lower_bound, 0.0)     # MPS default lower bound
    ub = something(b.upper_bound, Inf)
    var = @variable(level, base_name = name, integer = b.is_integer)
    isfinite(lb) && set_lower_bound(var, lb)
    isfinite(ub) && set_upper_bound(var, ub)
    return var
end

"""
Normalize a two-term follower row to `a*y + b*x <= c` with `a > 0`.
Returns `(y, a, b, c)` or `nothing`.
"""
function _two_term_le(mps::MPSData, row::String, x::String, follower_vars)
    entries = get(mps.columns, row, Tuple{String,Number}[])
    length(entries) == 2 || return nothing
    sign = row in mps.rows_less_than ? 1.0 : row in mps.rows_greater_than ? -1.0 : return nothing
    ycol = findfirst(e -> e[1] != x, entries)
    xcol = findfirst(e -> e[1] == x, entries)
    (isnothing(ycol) || isnothing(xcol)) && return nothing
    y = entries[ycol][1]
    y in follower_vars || return nothing
    a, b, c = sign * entries[ycol][2], sign * entries[xcol][2], sign * get(mps.rhs, row, 0.0)
    a > 0 || return nothing
    return (y, a, b, c)
end

"""
    read_bobilib(mps_file, aux_file; follower_name = "Follower") -> JuBiCModel

Read a bilevel instance in the BOBILib / MibS file format (an MPS file and an
AUX file) into a `JuBiCModel` with a single follower.

Leader variables that appear in follower constraints are turned into linking:

- A row `y <= C x` (`C >= 1`, `y` binary) becomes the linking `y <= x`.
- A row `y <= C (1 - x)` becomes the linking `y <= x̄` with a new leader variable
  `x̄ = 1 - x` (named `x_compl`).
- Otherwise, `x` must be binary. The follower gets a copy `x_copy` of `x`, which
  is fixed to `x` by two linking constraints (`x_copy <= x` and
  `1 - x_copy <= x̄`).

Leader constraints that contain follower variables are recorded as model issues,
so the compatibility check reports them. Variables keep their names in the
files; look them up with `variable_by_name(model, name)`.
"""
function read_bobilib(mps_file::AbstractString, aux_file::AbstractString; follower_name="Follower")
    mps = _read_mps(String(mps_file))
    aux = _read_aux(String(aux_file))
    model = JuBiCModel()
    F = Follower(model, follower_name)
    follower_vars = aux.variables

    vars = Dict{String,VariableRef}()
    for name in sort!(collect(keys(mps.bounds)))
        level = name in follower_vars ? F : Upper(model)
        vars[name] = _new_variable!(level, name, mps.bounds[name])
    end

    follower_rows = [row for row in vcat(mps.rows_less_than, mps.rows_greater_than, mps.rows_equal) if row in aux.constraints]
    rows_of = Dict{String,Vector{String}}()
    for row in follower_rows, (name, _) in get(mps.columns, row, Tuple{String,Number}[])
        name in follower_vars && continue
        push!(get!(rows_of, name, String[]), row)
    end

    complements = Dict{String,VariableRef}()
    function complement(x::String)
        get!(complements, x) do
            xbar = @variable(Upper(model), base_name = x * _COMPLEMENT_SUFFIX, binary = true)
            @constraint(Upper(model), vars[x] + xbar == 1)
            xbar
        end
    end

    # Classify a follower row containing leader variable x as a direct link
    # (y <= C x) or a complement link (y <= C (1 - x)), C >= 1, y binary.
    function link_pattern(row, x)
        simple = _two_term_le(mps, row, x, follower_vars)
        isnothing(simple) && return nothing
        y, a, b, c = simple
        _is_binary_bound(mps.bounds[y]) || return nothing
        iszero(c) && b < 0 && -b / a >= 1 && return (:direct, y)
        b > 0 && c == b && b / a >= 1 && return (:complement, y)
        return nothing
    end
    _key(base, k) = k == 1 ? base : "$(base)_$(k)"

    consumed = Set{String}()           # follower rows replaced by linking
    copies = Dict{String,VariableRef}()   # leader variable => follower copy
    for x in sort!(collect(keys(rows_of)))
        rows = rows_of[x]
        patterns = [link_pattern(row, x) for row in rows]
        if _is_binary_bound(mps.bounds[x]) && all(!isnothing, patterns)
            ndirect, ncompl = 0, 0
            for (row, (kind, y)) in zip(rows, patterns)
                if kind == :direct
                    ndirect += 1
                    key = _key(x, ndirect)
                    add_linking!(F, [key], Dict(key => vars[y]), Dict(key => vars[x]))
                else
                    ncompl += 1
                    key = _key(x * _COMPLEMENT_SUFFIX, ncompl)
                    add_linking!(F, [key], Dict(key => vars[y]), Dict(key => complement(x)))
                end
                push!(consumed, row)
            end
            continue
        end
        _is_binary_bound(mps.bounds[x]) || throw(UnsupportedInstanceFormatError(
            "Unsupported instance: the leader variable '$x' appears in follower constraints but is not binary. " *
            "JuBiC needs binary linking between the levels."))
        xc = @variable(F, base_name = x * _COPY_SUFFIX, binary = true)
        xbarc = @variable(F, base_name = x * _COMPLEMENT_SUFFIX * _COPY_SUFFIX, binary = true)
        @constraint(F, xc + xbarc == 1)
        key = x * _COMPLEMENT_SUFFIX
        add_linking!(F, [x, key], Dict(x => xc, key => xbarc), Dict(x => vars[x], key => complement(x)))
        copies[x] = xc
    end

    for (rows, sense) in ((mps.rows_less_than, :le), (mps.rows_greater_than, :ge), (mps.rows_equal, :eq))
        for row in rows
            row in consumed && continue
            entries = get(mps.columns, row, Tuple{String,Number}[])
            isempty(entries) && continue
            is_follower = row in aux.constraints
            expr = AffExpr(0.0)
            for (name, coef) in entries
                var = is_follower && haskey(copies, name) ? copies[name] : vars[name]
                add_to_expression!(expr, Float64(coef), var)
            end
            level = is_follower ? F : Upper(model)
            rhs = Float64(get(mps.rhs, row, 0.0))
            if sense == :le
                @constraint(level, expr <= rhs, base_name = row)
            elseif sense == :ge
                @constraint(level, expr >= rhs, base_name = row)
            else
                @constraint(level, expr == rhs, base_name = row)
            end
        end
    end

    length(mps.rows_natural) <= 1 || throw(UnsupportedInstanceFormatError("Multiple objective rows are not supported."))
    leader_obj = AffExpr(0.0)
    if length(mps.rows_natural) == 1
        objrow = mps.rows_natural[1]
        for (name, coef) in get(mps.columns, objrow, Tuple{String,Number}[])
            add_to_expression!(leader_obj, Float64(coef), vars[name])
        end
        add_to_expression!(leader_obj, -Float64(get(mps.rhs, objrow, 0.0)))   # MPS: RHS of the objective row = -constant
    end
    @objective(Upper(model), Min, leader_obj)
    @objective(F, Min, sum((Float64(coef) * vars[name] for (name, coef) in aux.objective); init=AffExpr(0.0)))
    return model
end

"""
    variable_by_name(model::JuBiCModel, name) -> Union{VariableRef,Nothing}

Look up a variable by name, first among the leader's variables, then among the
followers' variables (in creation order).
"""
function JuMP.variable_by_name(m::JuBiCModel, name::AbstractString)
    var = JuMP.variable_by_name(m.leader, name)
    isnothing(var) || return var
    for f in m.followers
        var = JuMP.variable_by_name(f.model, name)
        isnothing(var) || return var
    end
    return nothing
end

############ Writing ############

_sanitize_name(s::AbstractString) = replace(String(s), r"[^A-Za-z0-9_\[\]\(\),.\-]" => "_")

function _unique_names(vars, base_names)
    used = Set{String}()
    names = Dict{VariableRef,String}()
    for (i, (var, base)) in enumerate(zip(vars, base_names))
        name = isempty(base) ? "v$(i)" : _sanitize_name(base)
        candidate, k = name, 1
        while candidate in used
            k += 1
            candidate = "$(name)_$(k)"
        end
        push!(used, candidate)
        names[var] = candidate
    end
    return names
end

"""Linear rows of a JuMP model as `(terms, sense, rhs)`; intervals become two rows."""
function _model_rows(model::JuMP.Model)
    rows = Tuple{AffExpr,Char,Float64}[]
    for (F, S) in list_of_constraint_types(model)
        F == AffExpr || continue
        for con in all_constraints(model, F, S)
            obj = constraint_object(con)
            func = copy(obj.func)
            c = JuMP.constant(func)
            func.constant = 0.0
            set = obj.set
            if set isa MOI.LessThan
                push!(rows, (func, 'L', set.upper - c))
            elseif set isa MOI.GreaterThan
                push!(rows, (func, 'G', set.lower - c))
            elseif set isa MOI.EqualTo
                push!(rows, (func, 'E', set.value - c))
            elseif set isa MOI.Interval
                push!(rows, (func, 'G', set.lower - c))
                push!(rows, (copy(func), 'L', set.upper - c))
            end
        end
    end
    return rows
end

function _write_bounds(io::IO, var::VariableRef, name::String)
    if is_binary(var)
        write(io, " BV bnd $(name)\n")
        return
    end
    lb = is_fixed(var) ? fix_value(var) : has_lower_bound(var) ? lower_bound(var) : -Inf
    ub = is_fixed(var) ? fix_value(var) : has_upper_bound(var) ? upper_bound(var) : Inf
    if is_fixed(var)
        write(io, " FX bnd $(name) $(lb)\n")
    elseif is_integer(var)
        write(io, " LI bnd $(name) $(isfinite(lb) ? lb : -1e9)\n")
        write(io, " UI bnd $(name) $(isfinite(ub) ? ub : 1e9)\n")
    else
        if !isfinite(lb) && !isfinite(ub)
            write(io, " FR bnd $(name)\n")
            return
        end
        write(io, isfinite(lb) ? " LO bnd $(name) $(lb)\n" : " MI bnd $(name)\n")
        isfinite(ub) && write(io, " UP bnd $(name) $(ub)\n")
    end
end

"""
    write_bobilib(model::JuBiCModel, name; folder = ".") -> (mps_file, aux_file)

Write `model` in the BOBILib / MibS file format: `name.mps` and `name.aux` in
`folder`. All followers are aggregated into one lower level, whose objective is
the sum of the follower objectives (exact, since the followers are
independent). The linking constraints become lower-level constraints
`y - x <= 0`. All objectives are written in minimization form. Objective
constants are not written (a warning is logged).
"""
function write_bobilib(m::JuBiCModel, name::AbstractString; folder::AbstractString=".")
    isempty(m.issues) || throw(ArgumentError(
        "The model has recorded issues ($(join(unique(i.code for i in m.issues), ", "))) and cannot be written. See check_compatibility(model, GBC()).",
    ))
    mkpath(folder)
    leader_vars = all_variables(m.leader)
    follower_vars = [(f, v) for f in m.followers for v in all_variables(f.model)]
    prefix(f) = length(m.followers) > 1 ? f.name * "_" : ""
    all_vars = vcat(leader_vars, last.(follower_vars))
    base = vcat([JuMP.name(v) for v in leader_vars], [prefix(f) * JuMP.name(v) for (f, v) in follower_vars])
    names = _unique_names(all_vars, base)
    lower_set = Set(last.(follower_vars))

    upper_rows = _model_rows(m.leader)
    lower_rows = Tuple{AffExpr,Char,Float64}[]
    for f in m.followers
        append!(lower_rows, _model_rows(f.model))
        for a in f.resources
            y, x = f.links[a]
            push!(lower_rows, (AffExpr(0.0, y => 1.0, x => -1.0), 'L', 0.0))
        end
    end
    rows = vcat(upper_rows, lower_rows)
    row_name(i) = "R" * lpad(string(i), 5, '0')

    leader_obj, r_terms = _split_upper_objective(m)
    upper_obj = copy(leader_obj)
    for r in values(r_terms)
        add_to_expression!(upper_obj, r)
    end
    lower_obj = AffExpr(0.0)
    for f in m.followers
        add_to_expression!(lower_obj, _follower_objective(f))
    end
    constants = (JuMP.constant(upper_obj), JuMP.constant(lower_obj))
    any(!iszero, constants) && @warn "write_bobilib: objective constants $(constants) (leader, followers) are not written."

    # column-wise coefficients
    entries = Dict{VariableRef,Vector{Tuple{String,Float64}}}(v => Tuple{String,Float64}[] for v in all_vars)
    for (var, coef) in upper_obj.terms
        iszero(coef) || push!(entries[var], ("OBJ", coef))
    end
    for (i, (func, _, _)) in enumerate(rows), (var, coef) in func.terms
        iszero(coef) || push!(entries[var], (row_name(i), coef))
    end

    mps_file = joinpath(folder, name * ".mps")
    aux_file = joinpath(folder, name * ".aux")
    open(mps_file, "w") do io
        write(io, "NAME          $(name)\nROWS\n N  OBJ\n")
        for (i, (_, sense, _)) in enumerate(rows)
            write(io, " $(sense)  $(row_name(i))\n")
        end
        write(io, "COLUMNS\n")
        for var in all_vars, (row, coef) in entries[var]
            write(io, "    $(rpad(names[var], 19)) $(rpad(row, 19)) $(coef)\n")
        end
        write(io, "RHS\n")
        for (i, (_, _, rhs)) in enumerate(rows)
            iszero(rhs) || write(io, "    $(rpad("rhs", 19)) $(rpad(row_name(i), 19)) $(rhs)\n")
        end
        write(io, "BOUNDS\n")
        for var in all_vars
            _write_bounds(io, var, names[var])
        end
        write(io, "ENDATA\n")
    end
    open(aux_file, "w") do io
        lower = [v for v in all_vars if v in lower_set]
        write(io, "@NAME\n$(name)\n@MPS\n$(name).mps\n")
        write(io, "@NUMVARS\n$(length(lower))\n@NUMCONSTRS\n$(length(lower_rows))\n")
        write(io, "@VARSBEGIN\n")
        for v in lower
            write(io, "$(names[v]) $(get(lower_obj.terms, v, 0.0))\n")
        end
        write(io, "@VARSEND\n@CONSTRSBEGIN\n")
        for i in (length(upper_rows) + 1):length(rows)
            write(io, row_name(i) * "\n")
        end
        write(io, "@CONSTRSEND\n")
    end
    return mps_file, aux_file
end
