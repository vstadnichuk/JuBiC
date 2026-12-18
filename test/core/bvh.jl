import MathOptInterface as MOI
using JuBiC, JuMP, Test

"""
Optimistic leader contribution φ(x) of the LP facility example with the joint
coupling constraint, by enumeration (`Inf` if x is not bilevel feasible). The
followers' optimal responses are unique: each customer uses their preferred
open facility.
"""
function bvh_facility_value(x)
    r, c1, c2 = [5, 1, 4], [1, 2, 3], [3, 2, 1]
    open = [a for a in 1:3 if x[a] > 0.5]
    isempty(open) && return Inf
    a1, a2 = open[argmin(c1[open])], open[argmin(c2[open])]
    (a1 == 2) + (a2 == 3) <= 1 + x[1] || return Inf
    return Float64(r[a1] + r[a2])
end

"""
The BVH cut of a leader decision x̂ is exact at x̂ (optimality cut with value
φ(x̂), or a violated feasibility cut if x̂ is not bilevel feasible) and valid at
every other bilevel-feasible x, which relies on the no-good term. The same holds
for the Pareto-selected cuts (`:core_point`, with the core point moving toward
every bilevel-feasible x̂ in turn, and `:coefficients`).
"""
function test_bvh_cuts(mode=:none)
    model, x, _, _, _, _ = build_interface_lp_facility_example(coupling=:joint)
    solver = BVH(threads_master=1, threads_sub=1)
    compiled = JuBiC.compile(model, solver, check_compatibility(model, solver), GurobiSolver())
    sub = only(compiled.instance.subproblems)
    params = JuBiC._params(solver, GurobiSolver(), mktempdir(), JuBiC.RunStats())
    foreach(m -> JuBiC._bvh_configure!(m, params, 1), JuBiC._bvh_models(sub))
    factory = () -> JuBiC.get_next_optimizer(GurobiSolver())
    for member in sub.members
        member.bound = JuBiC._bvh_follower_bound(member, factory)
    end

    pareto = nothing
    if mode != :none
        P = JuBiC._bvh_pareto_model(sub, factory)
        JuBiC._bvh_configure!(P.model, params, 1)
        pareto = JuBiC.BVHParetoContext(mode, Dict(sub.name => P), JuBiC._bvh_initial_core(sub.leader_vars),
            Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Float64}(0.0))
    end

    xs = [Dict(compiled.leader_map[x[a]] => Float64(bits >> (a - 1) & 1) for a in 1:3) for bits in 0:7]
    point(xh) = [xh[compiled.leader_map[x[a]]] for a in 1:3]
    checks = Pair{String,Bool}[]
    for xhat in xs
        φ = bvh_facility_value(point(xhat))
        cuts = JuBiC.bvh_separate(sub, xhat, 60.0; pareto)
        isnothing(pareto) || !isfinite(φ) || JuBiC._bvh_update_core!(pareto.core, xhat)
        exact = isfinite(φ) ? (length(cuts) == 1 && !cuts[1].feasibility && isapprox(cuts[1].value_at_xhat, φ; atol=1e-5)) :
                              all(c -> c.feasibility && c.value_at_xhat > 1e-6, cuts)
        push!(checks, "exact at $(point(xhat))" => exact)
        for xother in xs
            φo = bvh_facility_value(point(xother))
            isfinite(φo) || continue
            valid = all(cuts) do c
                JuBiC._bvh_cut_value(c.constant, c.coeffs, xother) <= (c.feasibility ? 0.0 : φo) + 1e-5
            end
            push!(checks, "cut of $(point(xhat)) valid at $(point(xother))" => valid)
        end
    end
    isnothing(pareto) || push!(checks, "Pareto LPs solved" => pareto.cuts[] > 0 && pareto.failures[] == 0)
    @test failed_checks(checks...) == String[]
end

@testset "Cuts: pareto=$(mode)" for mode in (:none, :core_point, :coefficients)
    test_bvh_cuts(mode)
end
