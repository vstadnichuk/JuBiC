# Solver objects of the JuBiC Interface.
#
# A solver object only holds *solver parameters* (how an algorithm runs).
# Properties of the problem instance (big-M values, custom follower
# subsolvers, ...) are *model parameters* and live on the `JuBiCModel`.

"""Supertype of all solver objects usable with `set_solver` / `optimize!`."""
abstract type AbstractJuBiCSolver end

"""
    OutputOptions(; folder = nothing, format = "lp", debug = false, write_logs = false)

Output settings shared by all solvers. With `folder = nothing`, a fresh
temporary folder is used per solve.
"""
Base.@kwdef struct OutputOptions
    folder::Union{Nothing,String} = nothing
    format::String = "lp"
    debug::Bool = false
    write_logs::Bool = false
end

"""
    GBC(; kwargs...)

JuBiC's generalized Benders cuts solver (the default solver).

# Solver parameters
- `mip`: `SolverWrapper` for all MIPs/LPs (default: a new `GurobiSolver()`).
- `time_limit = 3600.0`, `seed = 42`, `threads_master = 8`, `threads_sub = 8`.
- `parallel_separation = false`, `parallel_subsolvers = 1`.
- `pareto = PARETO_OPTIMALITY_ONLY`, `warmstart = true`, `trim_coeff = true`. Both Pareto settings
  maximize the cut value at a reference point among the optimal connector solutions:
  `PARETO_OPTIMALITY_ONLY` at a fixed heuristic point (small coefficients), `PARETO_CORE_POINT` at
  the core point of Papadakos (LP connectors).
- `partial_decomposition = true`: copy the LP relaxation of each follower into the master.
- `big_m_with_lc = false`: strengthen cuts with BlC-style coefficients (needs bilevel-capable follower subsolvers).
- `integer_objective = false`: the follower contributions to the leader objective are integral.
- `connector = :dual`: how the connector LP of each follower is solved. `:dual` solves the
  connector LP itself (row generation), `:primal` solves its Dantzig-Wolfe primal (column
  generation) and reads the cut from the duals, `:combinatorial` computes the cut without
  an LP solver (closed-form master and greedy cover, pricing with the follower subsolver).
- `combinatorial_cover = :incremental`: with `connector = :combinatorial`, `:incremental` keeps
  the cover of the previous round and covers only the new rows while `s` and `g` are unchanged;
  `:rebuild` computes the greedy cover from scratch in every round.
- `infinity = 1e9`, `connector_s_bound = nothing`, `g_round_digit = 0`,
  `pareto_band_tolerance = 1e-4`, `blc_pareto_band_tolerance = 1e-4`: numerical settings.
  `infinity` bounds the connector LP only in feasibility cuts of followers whose subsolver
  cannot price with leader weight 0 (the Core A* subsolver, and custom subsolvers set with
  `zero_leader_weight = false`). `connector_s_bound` is an optional permanent upper bound on
  `s` of the dual connector.
- `output = OutputOptions()`.
"""
Base.@kwdef struct GBC <: AbstractJuBiCSolver
    mip::Union{Nothing,SolverWrapper} = nothing
    time_limit::Float64 = 3600.0
    seed::Int = 42
    threads_master::Int = 8
    threads_sub::Int = 8
    parallel_separation::Bool = false
    parallel_subsolvers::Int = 1
    pareto::ParetoCut = PARETO_OPTIMALITY_ONLY
    warmstart::Bool = true
    big_m_with_lc::Bool = false
    trim_coeff::Bool = true
    partial_decomposition::Bool = true
    integer_objective::Bool = false
    connector::Symbol = :dual
    combinatorial_cover::Symbol = :incremental
    infinity::Float64 = 1e9
    connector_s_bound::Union{Nothing,Float64} = nothing
    g_round_digit::Int = 0
    pareto_band_tolerance::Float64 = 1e-4
    blc_pareto_band_tolerance::Float64 = 1e-4
    output::OutputOptions = OutputOptions()
end

"""
    BlC(; kwargs...)

JuBiC's Benders-like cuts solver. The big-M values of the cuts are either
provided by the user (model parameter, see `set_big_m`) or generated
automatically through Lagrangian duals.

# Solver parameters
- `big_m = :auto_if_missing`: `:user` (use the model's big-M; warns and falls
  back to automatic generation if missing), `:auto` (always generate), or
  `:auto_if_missing` (use the model's big-M if set for all followers, otherwise generate).
- `follower = :auto`: bilevel subsolver used with automatic big-M generation, which needs one for every follower:
  `:auto` (the custom bilevel subsolver set with `set_bilevel_subsolver`; a follower without one makes the model incompatible),
  `:jump` (built-in bilevel JuMP subsolver; needs big-M values itself), or `:mibs` (bilevel subproblems solved by MibS).
- `mip`, `time_limit = 3600.0`, `seed = 42`, `threads_master = 8`, `threads_sub = 8`,
  `parallel_separation = false`, `parallel_subsolvers = 1`, `integer_objective = false`.
- Automatic big-M only: `pareto = PARETO_OPTIMALITY_ONLY`, `warmstart = true`,
  `infinity = 1e9`, `blc_pareto_band_tolerance = 1e-4`.
- `output = OutputOptions()`.
"""
Base.@kwdef struct BlC <: AbstractJuBiCSolver
    big_m::Symbol = :auto_if_missing
    follower::Symbol = :auto
    mip::Union{Nothing,SolverWrapper} = nothing
    time_limit::Float64 = 3600.0
    seed::Int = 42
    threads_master::Int = 8
    threads_sub::Int = 8
    parallel_separation::Bool = false
    parallel_subsolvers::Int = 1
    integer_objective::Bool = false
    pareto::ParetoCut = PARETO_OPTIMALITY_ONLY
    warmstart::Bool = true
    infinity::Float64 = 1e9
    blc_pareto_band_tolerance::Float64 = 1e-4
    output::OutputOptions = OutputOptions()
end

"""
    MibS(; time_limit = 3600.0, mip = nothing, output = OutputOptions())

The MibS solver (AddOn). Several followers are merged into one lower level.
`mip` is only used while building the MibS input.
"""
Base.@kwdef struct MibS <: AbstractJuBiCSolver
    time_limit::Float64 = 3600.0
    mip::Union{Nothing,SolverWrapper} = nothing
    output::OutputOptions = OutputOptions()
end

"""
    StrongDuality(; product = :indicator, mip = nothing, time_limit = 3600.0,
                    seed = 42, threads = 8, output = OutputOptions())

Strong-duality reformulation (AddOn, experimental). Every follower is replaced
by its LP relaxation, its dual and a strong-duality constraint, which gives one
single-level MIP that is solved directly. The result is only correct if the LP
relaxation of every follower has an integral optimal solution for every leader
decision (for example, a totally unimodular follower); JuBiC does not check this.

# Solver parameters
- `product = :indicator`: linearization of the products of leader variables and
  duals; `:indicator` (indicator constraints) or `:big_m` (needs big-M values
  bounding the duals, set with `set_big_m`).
- `mip`, `time_limit`, `seed`, `threads`, `output`: as for the other solvers.
"""
Base.@kwdef struct StrongDuality <: AbstractJuBiCSolver
    product::Symbol = :indicator
    mip::Union{Nothing,SolverWrapper} = nothing
    time_limit::Float64 = 3600.0
    seed::Int = 42
    threads::Int = 8
    output::OutputOptions = OutputOptions()
end

"""
    BVH(; kwargs...)

The Benders subproblem decomposition of Byeon and Van Hentenryck
([arXiv:1902.04375](https://arxiv.org/abs/1902.04375)) for bilevel problems with
LP followers, in its numerically stable version: the cuts combine the duals of
the leader's response problem with a no-good term over the binary leader
variables of the linking constraints. Followers that share coupling
constraints are separated together.

# Solver parameters
- `mip`, `time_limit = 3600.0`, `seed = 42`, `threads_master = 8`, `threads_sub = 8`.
- `parallel_separation = false`, `parallel_subsolvers = 1`: separate the followers concurrently.
- `partial_decomposition = true`: copy the follower constraints, linking and
  coupling constraints into the master (the initial master of the paper).
- `pareto = :none`: choice among the optimal dual solutions of the response
  problem. `:core_point` takes the cut with the largest value at a core point
  (Magnanti–Wong; the core point starts at 0.5 and moves halfway to every new
  incumbent, as proposed by Papadakos). `:coefficients` takes the cut with the
  smallest weighted sum of its coefficients, like GBC's `PARETO_OPTIMALITY_ONLY`.
  Both solve one extra LP per optimality cut.
- `output = OutputOptions()`.
"""
Base.@kwdef struct BVH <: AbstractJuBiCSolver
    mip::Union{Nothing,SolverWrapper} = nothing
    time_limit::Float64 = 3600.0
    seed::Int = 42
    threads_master::Int = 8
    threads_sub::Int = 8
    parallel_separation::Bool = false
    parallel_subsolvers::Int = 1
    partial_decomposition::Bool = true
    pareto::Symbol = :none
    output::OutputOptions = OutputOptions()
end

function _check_bvh_pareto(mode::Symbol)
    mode in BVH_PARETO_MODES ||
        throw(ArgumentError("Unknown BVH pareto setting :$(mode). Supported: $(join((":" * string(m) for m in BVH_PARETO_MODES), ", "))."))
    return mode
end

solver_name(s::AbstractJuBiCSolver) =string(nameof(typeof(s)))

_output(s::AbstractJuBiCSolver) = s.output

_mip_wrapper(s::AbstractJuBiCSolver) = isnothing(s.mip) ? GurobiSolver() : s.mip

"""
    set_solver(model::JuBiCModel, solver::AbstractJuBiCSolver)

Select the solver used by `optimize!(model)`. Without a call, `GBC()` is used.
"""
function set_solver(m::JuBiCModel, solver::AbstractJuBiCSolver)
    m.solver = solver
    return nothing
end

"""Return the solver `optimize!(model)` will use."""
selected_solver(m::JuBiCModel) = isnothing(m.solver) ? GBC() : m.solver

############ Solver registry (used by configuration files / Benchmark) ############

const _SOLVER_REGISTRY = Dict{String,Any}(
    "GBC" => GBC,
    "BlC" => BlC,
    "MibS" => MibS,
    "StrongDuality" => StrongDuality,
    "BVH" => BVH,
)

"""
    register_solver!(name::AbstractString, constructor)

Make a solver constructible from configuration data via `solver_from_config`.
"""
function register_solver!(name::AbstractString, constructor)
    _SOLVER_REGISTRY[String(name)] = constructor
    return nothing
end

"""
    solver_from_config(config::AbstractDict) -> AbstractJuBiCSolver

Build a solver object from a dictionary such as
`Dict("solver" => "GBC", "time_limit" => 60, "pareto" => "OPT")`. All
remaining entries are passed as keyword arguments.
"""
function solver_from_config(config::AbstractDict)
    haskey(config, "solver") || throw(ArgumentError("The solver configuration needs an entry \"solver\"."))
    name = String(config["solver"])
    haskey(_SOLVER_REGISTRY, name) || throw(ArgumentError(
        "Unknown solver \"$(name)\". Known solvers: $(join(sort(collect(keys(_SOLVER_REGISTRY))), ", ")).",
    ))
    kwargs = Dict{Symbol,Any}()
    for (key, value) in config
        key == "solver" && continue
        kwargs[Symbol(key)] = _config_value(Symbol(key), value, name)
    end
    return _SOLVER_REGISTRY[name](; kwargs...)
end

function _config_value(key::Symbol, value, solver::AbstractString="")
    if key == :pareto && value isa AbstractString && solver == "BVH"
        return Symbol(value)   # :none, :core_point, :coefficients
    elseif key == :pareto && value isa AbstractString
        lookup = Dict("None" => PARETO_NONE, "OPT" => PARETO_OPTIMALITY_ONLY, "Both" => PARETO_OPTIMALITY_AND_FEASIBILITY,
                      "Core" => PARETO_CORE_POINT)
        haskey(lookup, value) || throw(ArgumentError("Unknown pareto setting \"$(value)\". Use None, OPT, Core, or Both."))
        return lookup[value]
    elseif key in (:big_m, :follower, :product, :connector) && value isa AbstractString
        return Symbol(value)
    elseif key == :output && value isa AbstractDict
        return OutputOptions(; (Symbol(k) => v for (k, v) in value)...)
    end
    return value
end
