import MathOptInterface as MOI
using JuBiC, JuMP, Test

"""`@coupling` stores coupling constraints as written and rejects constraints without follower variables."""
function test_coupling_modeling()
    model, x, y1, y2, F1, F2 = build_interface_coupling_example()
    @test length(model.couplings) == 1
    key, func, sense = only(model.couplings)
    @test isnothing(key) && sense == :le && func == y1[2] + y2[3] - 1 - x[1]
    @test isempty(model.issues)

    @coupling(model, [a in 1:3], y1[a] + y2[a] <= 1 + x[a])          # indexed form
    @test [c[1] for c in model.couplings[2:end]] == [1, 2, 3]
    add_coupling_constraint!(Upper(model), :k, y1[1] - x[2], :ge)
    @test model.couplings[end][1] == :k

    @test_throws ArgumentError @coupling(model, x[1] + x[2] <= 1)     # no follower variable
    other = JuBiCModel()
    @variable(Upper(other), w, Bin)
    @test_throws ArgumentError @coupling(model, y1[1] + w <= 1)       # variable of another model

    # @constraint at the leader level with follower variables is recorded as an issue
    m2, x2, z1, _, _, _ = build_interface_facility_example()
    @constraint(Upper(m2), z1[2] <= x2[1])
    @test [i.code for i in m2.issues] == [:coupling_constraint]
    @test occursin("@coupling", only(m2.issues).message)
end

"""BlC and StrongDuality solve models with coupling constraints; GBC rejects them."""
function test_coupling_solves()
    for solver in (BlC(big_m=:user, integer_objective=true, time_limit=60.0, threads_master=1, threads_sub=1),
                   StrongDuality(time_limit=60.0, threads=1))
        model, x, y1, y2, F1, F2 = build_interface_coupling_example()
        set_big_m(model, (a, follower) -> 10.0)
        result = optimize!(model, solver)
        ok = result.status == MOI.OPTIMAL && isapprox(objective_value(model), 8.0; atol=1e-6) &&
             round.(value(model, x).data) == [1.0, 1.0, 0.0] &&
             value(model, y1).data ≈ [1.0, 0.0, 0.0] && value(model, y2).data ≈ [0.0, 1.0, 0.0]
        ok || @error "Coupling example with $(result.solver)" result.status result.objective_value result.error
        @test ok
    end

    model, _, _, _, _, _ = build_interface_coupling_example()
    @test optimize!(model, GBC()).status == MOI.INVALID_MODEL
    @test :coupling_constraint in [i.code for i in compatibility_report(model).issues]
end

@testset "Modeling" begin test_coupling_modeling() end
@testset "Solving" begin test_coupling_solves() end
