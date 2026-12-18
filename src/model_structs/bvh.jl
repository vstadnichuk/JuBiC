# Master and subsolver of the BVH solver (Benders subproblem decomposition of
# Byeon and Van Hentenryck for bilevel problems with LP followers).

"""
A follower row whose right-hand side depends on the leader decision:

    lhs(y)  <sense>  rhs0 - sum(coef * x for (x, coef) in x_terms)

`con` is the row in the model that holds it, `x_terms` refer to the leader
variables of the master. The right-hand side is updated for every leader
decision with `_bvh_set_rhs!`.
"""
struct BVHRow
    con::ConstraintRef
    rhs0::Float64
    x_terms::Vector{Tuple{VariableRef,Float64}}
end

"""
One follower of the JuBiC model inside a `SubSolverBVH`.

- `name`: the follower's name.
- `model`: the follower LP `min c(y)` with its linking rows `rows`.
- `objective`: `c(y)` in `model`.
- `oracle`: a custom subsolver (see `FollowerQuery`) that replaces the solve of
  `model` for a fixed leader decision, or `nothing`.
- `resources`: resource => master leader variable of the linking `y_a <= x_a`
  (used to build the queries of `oracle`).
- `value_row`: the row `c(y) <= O` of this follower in the response model of
  the subsolver.
- `nogood`: the binary master leader variables in the linking rows; the
  no-good term of the cuts is formed over them.
- `bound`: an upper bound `M` on the follower objective; `nothing` until it is
  computed at the start of the solve, unless the user provided one.
- `dual_value`: with dual bounds (`set_big_m`), the dual objective `λ'b(x)` of
  the follower as an expression in master variables (dual variables `λ` with
  dual feasibility and McCormick products, see `_bvh_dual_block!`); the cuts
  then use it instead of the no-good term. `nothing` otherwise.
"""
mutable struct BVHMember
    name::String
    model::JuMP.Model
    rows::Vector{BVHRow}
    objective::AffExpr
    oracle::Union{Nothing,Function}
    resources::Dict{Any,VariableRef}
    value_row::ConstraintRef
    nogood::Vector{VariableRef}
    bound::Union{Nothing,Float64}
    dual_value::Union{Nothing,AffExpr}
end

BVHMember(name, model, rows, objective, oracle, resources, value_row, nogood, bound) =
    BVHMember(name, model, rows, objective, oracle, resources, value_row, nogood, bound, nothing)

"""
    SubSolverBVH

A follower of the BVH solver. It consists of one or more followers of the
JuBiC model (`members`) that share coupling constraints. For a leader
decision, BVH computes the optimal value `O_k` of every member and then solves
the response model

    min  sum_k r_k(y_k)
    s.t. follower constraints and linking rows of all members,
         coupling constraints of the members,
         c_k(y_k) <= O_k                                   for all members k.

`response_rows` are the rows of the response model whose right-hand side
depends on the leader (linking and coupling rows). `leader_vars` are all master
leader variables in these rows.
"""
struct SubSolverBVH <: SubSolver
    name::String
    members::Vector{BVHMember}
    response::JuMP.Model
    response_rows::Vector{BVHRow}
    leader_vars::Vector{VariableRef}
end

name(sub::SubSolverBVH) = sub.name

function check(sub::SubSolverBVH, params::SolverParam)
    isempty(sub.members) && error("The BVH subsolver $(sub.name) has no follower.")
    for member in sub.members, var in all_variables(member.model)
        (is_binary(var) || is_integer(var)) && error(
            "Follower $(member.name) of the BVH subsolver $(sub.name) has the integer variable $(var). BVH needs LP followers.")
    end
    return nothing
end

function set_nthreads(sub::SubSolverBVH, n)
    for model in _bvh_models(sub)
        set_attribute(model, MOI.NumberOfThreads(), Int(n))
    end
    return nothing
end

_bvh_models(sub::SubSolverBVH) = vcat([m.model for m in sub.members], [sub.response])

"""
A row of the Pareto model of a `SubSolverBVH` (see `BVHPareto`).

- `kind = :link`: copy of the response row `sub.response_rows[index]` (an
  equality row is split into a `<=` and a `>=` row),
- `kind = :value`: copy of the value row of member `index`,
- `kind = :fixed`: any other row, including variable bounds other than 0, with
  the right-hand side `rhs`.

`sense` is `-1` for `<=`, `1` for `>=` and `0` for `==`.
"""
struct BVHParetoRow
    con::ConstraintRef
    kind::Symbol
    index::Int
    sense::Int
    rhs::Float64
end

"""
Pareto model of a `SubSolverBVH`: the response model in the form of Papadakos
(2008),

    min  r(y) - (D* - C - tol) μ
    s.t. A_i y <sense> q_i + b̂_i μ    for all rows i,   μ >= 0,

with the right-hand sides `b̂` of the separated leader decision and the
objective constant `C` of the response model. Its row duals `π` are the dual
solutions of the response model that are optimal up to `tol` (`b̂'π + C >= D* - tol`)
and maximize `q'π`.
"""
struct BVHPareto
    model::JuMP.Model
    mu::VariableRef
    rows::Vector{BVHParetoRow}
    objective_constant::Float64
end

"""
State of the Pareto cut selection of the BVH solver during a solve.

- `mode`: `:core_point` (largest cut value at the core point, Magnanti–Wong) or
  `:coefficients` (smallest weighted sum of the cut coefficients).
- `models`: the `BVHPareto` model of every subsolver (by name).
- `core`: the core point over the master leader variables.
"""
struct BVHParetoContext
    mode::Symbol
    models::Dict{String,BVHPareto}
    core::Dict{VariableRef,Float64}
    cuts::Threads.Atomic{Int}
    failures::Threads.Atomic{Int}
    time::Threads.Atomic{Float64}
end

"""
    BVHMaster(model, t, leader_vars, sub_names)

Master problem of the BVH solver: the leader problem with one variable
`t[name]` per BVH subsolver that estimates its contribution to the leader
objective, optionally with the follower constraints (partial decomposition).
`leader_vars` are the master leader variables that appear in some follower or
coupling row.
"""
struct BVHMaster
    model::JuMP.Model
    t::Dict{String,VariableRef}
    leader_vars::Vector{VariableRef}
    sub_names::Vector{String}

    # Set when the master's incumbent was not separated (time limit), as in `Master`.
    incumbent_override::Base.RefValue{Union{Nothing,Dict{VariableRef,Float64}}}
end

BVHMaster(model, t, leader_vars, sub_names) =
    BVHMaster(model, t, leader_vars, sub_names, Ref{Union{Nothing,Dict{VariableRef,Float64}}}(nothing))

function check(master::BVHMaster, params::SolverParam)
    objective_sense(master.model) == MOI.MIN_SENSE || error("The BVH master must be a minimization problem.")
    for name in master.sub_names
        haskey(master.t, name) || error("The BVH master has no variable t for subsolver $(name).")
    end
    return nothing
end
