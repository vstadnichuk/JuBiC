import MathOptInterface as MOI
using JuBiC, JuMP, BilevelJuMP, Test

# A variable that also appears in the other level is marked UPPER_BOTH or LOWER_BOTH.
_level(v::BilevelJuMP.BilevelVariableRef) =
    BilevelJuMP.mylevel(v) in (BilevelJuMP.UPPER_ONLY, BilevelJuMP.UPPER_BOTH) ? BilevelJuMP.UPPER_ONLY : BilevelJuMP.LOWER_ONLY
_level(c::BilevelJuMP.BilevelConstraintRef) = BilevelJuMP.level(c)

"""
The facility example with an extra named leader constraint, a general linking
constraint and a coupling constraint, for the structure tests.
"""
function _conversion_example()
    model, x, y1, y2, F1, F2 = build_interface_coupling_example()
    @constraint(Upper(model), cap, x[1] + x[2] + x[3] <= 3)
    @variable(F1, 0 <= s <= 2, Int, start = 1)
    @linking(F1, [k in [:s]], s <= 2x[1])
    return model, x, y1, y2, F1, F2, cap, s
end

"""`to_bileveljump` copies the model one to one; linking goes to the lower and coupling to the upper level."""
function test_bileveljump_structure()
    model, x, y1, y2, F1, F2, cap, s = _conversion_example()
    bm, refs = to_bileveljump(model)
    up, low = BilevelJuMP.UPPER_ONLY, BilevelJuMP.LOWER_ONLY
    eq1 = only(all_constraints(F1.data.model, AffExpr, MOI.EqualTo{Float64}))
    @test failed_checks(
        "leader variables in the upper level" => all(_level(v) == up for v in refs[x]),
        "follower variables in the lower level" => all(_level(v) == low for v in vcat(collect(refs[y1]), collect(refs[y2]), refs[s])),
        "names kept" => JuMP.name(refs[x[2]]) == "x[2]" && JuMP.name(refs[cap]) == "cap",
        "bounds, integrality and start kept" => is_integer(refs[s]) && upper_bound(refs[s]) == 2 && is_binary(refs[y1[1]]),
        "leader constraint in the upper level" => _level(refs[cap]) == up,
        "equality kept" => _level(refs[eq1]) == low && constraint_object(refs[eq1]).set == MOI.EqualTo(1.0),
        "linking in the lower level" => all(_level(linking_constraint(refs, F1, a)) == low for a in 1:3) &&
                                        _level(linking_constraint(refs, "Customer1", :s)) == low,
        "general linking as written" => constraint_object(linking_constraint(refs, F1, :s)).set == MOI.LessThan(0.0),
        "coupling in the upper level" => length(refs.coupling) == 1 && _level(only(refs.coupling).second) == up,
        "upper objective as written" => objective_sense(Upper(bm)) == MOI.MIN_SENSE &&
                                        JuMP.coefficient(objective_function(Upper(bm)), refs[y1[1]]) == 5,
        "lower objective is the sum" => JuMP.coefficient(objective_function(Lower(bm)), refs[y1[3]]) == 3 &&
                                        JuMP.coefficient(objective_function(Lower(bm)), refs[y2[3]]) == 1,
        "unique names registered" => bm[:x] == refs[x] && bm[:cap] == refs[cap],
    ) == String[]
    @test num_variables(model.leader) + sum(num_variables(f.model) for f in model.followers) == num_variables(bm)

    # followers with different objective senses: the lower level minimizes their sum
    m2, x2, z1, z2 = build_interface_two_follower()
    @objective(Follower(m2, "SubTwo2"), Max, z2[1])
    bm2, refs2 = to_bileveljump(m2)
    @test objective_sense(Lower(bm2)) == MOI.MIN_SENSE
    @test JuMP.coefficient(objective_function(Lower(bm2)), refs2[z2[1]]) == -1

    # models that cannot be converted
    @test_throws ArgumentError to_bileveljump(interface_model_variant("follower_issues"))
    only_oracle = JuBiCModel()
    @variable(Upper(only_oracle), w, Bin)
    set_subsolver(Follower(only_oracle, "f"), q -> infeasible_response())
    @test_throws ArgumentError to_bileveljump(only_oracle)
end

"""
A model with a continuous follower, solved by BilevelJuMP's own reformulation.

The leader opens x[a], the follower picks y with y1 + y2 <= 1 and y[a] <= x[a]
and maximizes y1 + 2 y2. The leader pays -x1 - x2 + 3 y2, so the optimum is
-1 at x = (1, 0), y = (1, 0).
"""
function test_bileveljump_solve()
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Lower(model)
    @variable(F, 0 <= y[1:2] <= 1)
    @constraint(F, budget, y[1] + y[2] <= 1)
    @linking(F, [a in 1:2], y[a] <= x[a])
    @objective(F, Max, y[1] + 2y[2])
    @objective(Upper(model), Min, -x[1] - x[2] + 3y[2])

    bm, refs = to_bileveljump(model, optimizer; mode=BilevelJuMP.SOS1Mode())
    set_silent(bm)
    BilevelJuMP.set_dual_upper_bound_hint(refs[budget], 10.0)
    optimize!(bm)
    @test termination_status(bm) == MOI.OPTIMAL
    @test isapprox(objective_value(bm), -1.0; atol=1e-6)
    @test isapprox(value.(refs[x]), [1.0, 0.0]; atol=1e-6)
    @test isapprox(value.(refs[y]), [1.0, 0.0]; atol=1e-6)
end

"""The MibS auxiliary file marks the lower-level rows of the MPS file, also with mixed `<=`, `>=` and `==` rows."""
function test_mibs_row_index()
    bm = BilevelModel()
    @variable(Upper(bm), 0 <= x <= 3, Int)
    @variable(Lower(bm), 0 <= y[1:2] <= 3, Int)
    @constraint(Upper(bm), x + y[1] <= 5)
    @constraint(Lower(bm), y[1] >= x - 2)
    @constraint(Lower(bm), y[1] + y[2] == x)
    @constraint(Lower(bm), y[2] <= 2)
    @constraint(Upper(bm), x >= 1)
    @objective(Upper(bm), Min, x - y[2])
    @objective(Lower(bm), Min, y[1])
    new_model, _, _, lower_constraints, _ = BilevelJuMP._build_single_model(bm, true)
    io = IOBuffer()
    write(io, new_model)
    mps = String(take!(io))
    rows = [last(split(strip(l))) for l in split(split(split(mps, "ROWS")[2], "COLUMNS")[1], '\n') if !isempty(strip(l))][2:end]
    index = JuBiC._mps_row_index(new_model)
    @test [rows[index[c]+1] for c in lower_constraints] == [MOI.get(new_model, MOI.ConstraintName(), c) for c in lower_constraints]
end

@testset "Conversion structure" begin test_bileveljump_structure() end
@testset "MibS row numbering" begin test_mibs_row_index() end
@testset "Solve with BilevelJuMP" begin test_bileveljump_solve() end
