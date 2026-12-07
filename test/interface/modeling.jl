using JuBiC, JuMP, Test
import MathOptInterface as MOI

@testset "Views and variables" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "u1")
    @variable(F, y[1:2], Bin)
    @test Upper(model)[:x] === x
    @test F[:y] === y
    @test JuMP.owner_model(x[1]) === model.leader
    @test JuMP.owner_model(y[1]) === F.data.model
    @test Follower(model, "u1").data === F.data            # same follower on second call
    @test Lower(model).data.name == "default"
    @test length(followers(model)) == 2
    # the same variable name may be used by several followers
    G = Follower(model, :u2)
    @variable(G, y[1:2], Bin)
    @test G.data.name == "u2"
    @test sprint(show, model) == "JuBiCModel with 2 leader variable(s), 3 follower(s), 0 linking resource(s)"
end

@testset "Linking" begin
    model = JuBiCModel()
    A = [:a, :b]
    @variable(Upper(model), x[A], Bin)
    F = Follower(model, "u1")
    @variable(F, y[A], Bin)
    @linking(F, [a in A], y[a] <= x[a])
    @test F.data.resources == [:a, :b]
    @test F.data.links[:a] == (y[:a], x[:a])

    # function form with dictionaries
    G = Follower(model, "u2")
    @variable(G, z[A], Bin)
    add_linking!(G, A, Dict(a => z[a] for a in A), Dict(a => x[a] for a in A))
    @test G.data.resources == [:a, :b]
    @test JuBiC._all_resources(model) == [:a, :b]

    # errors in the linking declaration are programming errors and throw
    @test_throws ArgumentError @linking(F, [a in [:a]], y[a] <= x[a])            # duplicate resource
    H = Follower(model, "u3")
    @variable(H, w[A], Bin)
    @test_throws ArgumentError @linking(H, [a in [:a]], y[a] <= x[a])            # y belongs to another follower
    @test_throws ArgumentError @linking(H, [a in [:a]], w[a] <= w[:b])           # x is not a leader variable
    @test_throws ArgumentError @linking(H, [a in [:a]], w[a] <= x[:b])           # resource :a already uses x[:a]
end

@testset "Plain constraints are not interpreted as linking" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Lower(model)
    @variable(F, y[1:2], Bin)
    ref = @constraint(F, y[1] <= x[1])
    @test ref isa JuBiC.RecordedConstraintRef
    @test isempty(F.data.resources)
    @test [issue.code for issue in model.issues] == [:leader_variable_in_follower]
end

@testset "Structural issues are recorded, not thrown" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "u1")
    G = Follower(model, "u2")
    @variable(F, y[1:2], Bin)
    @variable(G, z[1:2], Bin)

    ref = @constraint(Upper(model), x[1] + y[1] <= 1)                # coupling constraint
    @test ref isa JuBiC.RecordedConstraintRef
    @constraint(F, y[1] + x[2] <= 1)                                  # leader variable, not a linking
    @constraint(F, y[1] + z[1] <= 1)                                  # two followers
    @objective(F, Min, y[1] + x[1])                                   # leader variable in follower objective
    codes = [issue.code for issue in model.issues]
    @test codes == [:coupling_constraint, :leader_variable_in_follower, :follower_coupling, :foreign_variable_in_follower_objective]
    @test !haskey(F.data.objective.terms, x[1])                      # dropped from the follower objective
    @test num_constraints(model.leader; count_variable_in_set_constraints=false) == 0
end

@testset "Objectives" begin
    model = JuBiCModel()
    @variable(Upper(model), x[1:2], Bin)
    F = Follower(model, "u1")
    @variable(F, y[1:2], Bin)
    G = Follower(model, "u2")
    @variable(G, z, Bin)
    @objective(Upper(model), Min, 3 + x[1] - x[2] + 10 * y[2] + 2z)
    leader, r = JuBiC._split_upper_objective(model)
    @test leader == 3 + x[1] - x[2]
    @test r["u1"] == 10 * y[2]
    @test r["u2"] == 2z
    @test JuBiC._objective_sign(model) == 1.0

    @objective(Upper(model), Max, x[1] + y[1])
    leader, r = JuBiC._split_upper_objective(model)
    @test leader == -1.0 * x[1]
    @test r["u1"] == -1.0 * y[1]
    @test JuBiC._objective_sign(model) == -1.0
    @test objective_sense(Upper(model)) == MOI.MAX_SENSE

    @objective(F, Max, y[1] + 2y[2])
    @test JuBiC._follower_objective(F.data) == -1.0 * y[1] - 2.0 * y[2]
    @test objective_function(F) == y[1] + 2y[2]

    other = JuBiCModel()
    @variable(Upper(other), v, Bin)
    @test_throws ArgumentError @objective(Upper(model), Min, v)       # variable of another model
end

@testset "Model parameters" begin
    model = JuBiCModel()
    F = Follower(model, "u1")
    @test !JuBiC.has_big_m(model, F.data)
    set_big_m(model, (a, f) -> 5.0)
    @test JuBiC.has_big_m(model, F.data)
    @test JuBiC._big_m_function(model, F.data)(1) == 5.0
    set_big_m(F, a -> 7.0)
    @test JuBiC._big_m_function(model, F.data)(1) == 7.0
    solve = q -> infeasible_response()
    set_subsolver(F, solve)
    @test F.data.subsolver === solve
end
