using JuBiC, JuMP, Test
import MathOptInterface as MOI

"""
A toy model in Interface syntax that uses every modeling element once. One
test each for: variables and constraints in the right JuMP models, linking,
objectives (stored in minimization form), and the model parameters.
"""
function test_toy_model_representation()
    model = JuBiCModel()
    A = [:a, :b]
    @variable(Upper(model), x[A], Bin)
    @constraint(Upper(model), x[:a] + x[:b] >= 1)
    F = Follower(model, "f1")
    @variable(F, y[A], Bin)
    @constraint(F, y[:a] + y[:b] <= 1)
    @objective(F, Max, y[:a] + 2y[:b])
    @linking(F, [a in A], y[a] <= x[a])
    G = Follower(model, :f2)
    @variable(G, z, Bin)
    add_linking!(G, [:a], Dict(:a => z), Dict(:a => x[:a]))
    @objective(G, Min, -z)
    @objective(Upper(model), Max, 3 + x[:a] - x[:b] + 10y[:b] + 2z)
    set_big_m(model, (a, follower) -> 5.0)
    set_big_m(G, a -> 7.0)
    subsolver = q -> infeasible_response()
    set_subsolver(G, subsolver)

    @testset "Variables and constraints" begin
        @test failed_checks(
            "registered names" => Upper(model)[:x] === x && F[:y] === y,
            "leader variables in the leader model" => JuMP.owner_model(x[:a]) === model.leader,
            "follower variables in their follower models" => JuMP.owner_model(y[:a]) === F.data.model && JuMP.owner_model(z) === G.data.model,
            "followers by name" => Follower(model, "f1").data === F.data && [f.data.name for f in followers(model)] == ["f1", "f2"],
            "leader constraint" => num_constraints(model.leader, AffExpr, MOI.GreaterThan{Float64}) == 1,
            "linking is not a follower constraint" => num_constraints(F.data.model, AffExpr, MOI.LessThan{Float64}) == 1,
            "no issues" => isempty(model.issues)) == String[]
    end
    @testset "Linking" begin
        @test failed_checks(
            "resources" => F.data.resources == [:a, :b] && G.data.resources == [:a],
            "variable pairs" => F.data.links[:b] == (y[:b], x[:b]) && G.data.links[:a] == (z, x[:a]),
            "all resources" => JuBiC._all_resources(model) == [:a, :b]) == String[]
    end
    @testset "Objectives" begin
        leader, r = JuBiC._split_upper_objective(model)
        @test failed_checks(
            "Max stored as Min" => JuBiC._objective_sign(model) == -1.0,
            "leader part" => leader == -3 - 1.0 * x[:a] + 1.0 * x[:b],
            "follower parts of the leader objective" => r["f1"] == -10.0 * y[:b] && r["f2"] == -2.0 * z,
            "follower objective" => JuBiC._follower_objective(F.data) == -1.0 * y[:a] - 2.0 * y[:b],
            "follower objective as written" => objective_function(F) == y[:a] + 2y[:b]) == String[]
    end
    @testset "Model parameters" begin
        @test failed_checks(
            "model big-M" => JuBiC._big_m_function(model, F.data)(:a) == 5.0,
            "follower big-M overrides the model's" => JuBiC._big_m_function(model, G.data)(:a) == 7.0,
            "subsolver" => G.data.subsolver === subsolver && isnothing(F.data.subsolver)) == String[]
    end
end

# General linking constraints, given as (lhs - rhs, sense) in the variables `v`:
# binary leader variables x, x2, binary follower variables y[1], y[2], the
# continuous follower variable z in [0, 5] and integer follower variables
# zi[1:5] in [0, 2]. Each case lists the resource keys of the transformed
# linking for the resource :r (`:x`, `:x2` stand for the leader variables).
const GENERAL_LINKING_CASES = [
    # name                       constraint                                linking keys
    ("y1 <= x (basic form)",     v -> (v.y[1] - v.x, :le),                 [:r]),
    ("2y1 <= 3x",                v -> (2v.y[1] - 3v.x, :le),               [:r]),
    ("3y1 <= 2x",                v -> (3v.y[1] - 2v.x, :le),               [:r, (:r, :x_compl)]),
    ("y1 == x",                  v -> (v.y[1] - v.x, :eq),                 [:r, (:r, :y_compl_x_compl)]),
    ("y1 >= x",                  v -> (v.y[1] - v.x, :ge),                 [(:r, :y_compl_x_compl)]),
    ("y1 <= 1 - x",              v -> (v.y[1] + v.x - 1, :le),             [(:r, :x_compl)]),
    ("3y1 + 2x >= 2",            v -> (3v.y[1] + 2v.x - 2, :ge),           [(:r, :y_compl)]),
    ("y1 + y2 <= 2x",            v -> (v.y[1] + v.y[2] - 2v.x, :le),       [(:x, :copy), (:x, :copy_compl)]),
    ("y1 + y2 <= x",             v -> (v.y[1] + v.y[2] - v.x, :le),        [(:x, :copy), (:x, :copy_compl)]),
    ("z <= 5x",                  v -> (v.z - 5v.x, :le),                   [(:x, :copy), (:x, :copy_compl)]),
    ("z <= x (continuous z)",    v -> (v.z - v.x, :le),                    [(:x, :copy), (:x, :copy_compl)]),
    ("sum(zi) <= x - y1",        v -> (sum(v.zi) - v.x + v.y[1], :le),     [(:x, :copy), (:x, :copy_compl)]),
    ("y2 <= x + x2",             v -> (v.y[2] - v.x - v.x2, :le),          [(:x, :copy), (:x, :copy_compl),
                                                                            (:x2, :copy), (:x2, :copy_compl)]),
]

_holds(v, sense::Symbol) = sense == :le ? v <= 1e-9 : sense == :ge ? v >= -1e-9 : abs(v) <= 1e-9
_holds(v, set::MOI.LessThan) = v <= set.upper + 1e-9
_holds(v, set::MOI.GreaterThan) = v >= set.lower - 1e-9
_holds(v, set::MOI.EqualTo) = abs(v - set.value) <= 1e-9

_affine_constraints(model) = [constraint_object(con) for (F, S) in list_of_constraint_types(model) if F == AffExpr
                              for con in all_constraints(model, F, S)]

"""The model of the general linking cases: leader x, x2 (binary), x3 (integer); follower y[1:2], z, zi[1:5]."""
function _general_linking_model()
    m = JuBiCModel()
    @variable(Upper(m), x, Bin)
    @variable(Upper(m), x2, Bin)
    @variable(Upper(m), 0 <= x3 <= 3, Int)
    F = Follower(m, "f")
    @variable(F, y[1:2], Bin)
    @variable(F, 0 <= z <= 5)
    @variable(F, 0 <= zi[1:5] <= 2, Int)
    return m, F, (; x, x2, x3, y, z, zi)
end

"""
Whether the transformed model `t` (leader and follower `g`) has a feasible
completion for the given values of the original variables. The auxiliary
variables (complements and copies, all binary) are enumerated.
"""
function _transformed_feasible(t, g, given::Dict{VariableRef,Float64})
    auxiliary = [v for v in vcat(all_variables(t.leader), all_variables(g.model)) if !haskey(given, v)]
    constraints = vcat(_affine_constraints(t.leader), _affine_constraints(g.model))
    for bits in Iterators.product(fill((0.0, 1.0), length(auxiliary))...)
        vals = merge(given, Dict(zip(auxiliary, bits)))
        all(vals[u] <= vals[v] for (u, v) in values(g.links)) &&
            all(_holds(value(v -> vals[v], con.func), con.set) for con in constraints) && return true
    end
    return false
end

"""
One general linking constraint: the user's model stays as written, and the
copy compiled for GBC, BlC and StrongDuality has the basic form with the
expected linking keys and is exact: for all values of the variables in the
constraint, the constraint holds if and only if the transformed model (linking,
complements, copies, constraints) has a feasible completion.
"""
function test_general_linking_case(constraint, keys_expected)
    m, F, v = _general_linking_model()
    func, sense = constraint(v)
    add_linking_constraint!(F, :r, func, sense)
    originals = vcat(all_variables(m.leader), all_variables(F.data.model))
    unchanged = num_variables(m.leader) == 3 && num_variables(F.data.model) == 8 &&
                isempty(_affine_constraints(m.leader)) && isempty(_affine_constraints(F.data.model))
    stored = length(F.data.resources) + length(F.data.general_links) == 1

    t, vmap = JuBiC._direct_linking_model(m)
    isnothing(vmap) && (vmap = Dict(u => u for u in originals))
    g = only(t.followers)
    leader_of = Dict(:x => v.x, :x2 => v.x2)
    keys_ok = Set(g.resources) == Set(k isa Tuple && haskey(leader_of, k[1]) ? (vmap[leader_of[k[1]]], k[2]) : k
                                      for k in keys_expected)

    # enumerate the variables of the constraint; all others are 0
    used = collect(keys(func.terms))
    domain(u) = is_binary(u) ? (0.0, 1.0) : u === v.z ? (0.0, 1.0, 5.0) : (0.0, 1.0, 2.0)
    exact = true
    for point in Iterators.product(map(domain, used)...)
        given = Dict{VariableRef,Float64}(u => 0.0 for u in originals)
        merge!(given, Dict(zip(used, point)))
        mapped = Dict{VariableRef,Float64}(vmap[u] => val for (u, val) in given)
        exact &= _holds(value(u -> given[u], func), sense) == _transformed_feasible(t, g, mapped)
    end
    @test failed_checks(
        "user model unchanged" => unchanged,
        "stored as one linking constraint" => stored,
        "basic form after compiling" => isempty(g.general_links),
        "linking keys" => keys_ok,
        "exact transformation" => exact) == String[]
end

"""Constraints of a single level are no linking constraints."""
function test_single_level_constraints_rejected()
    m, F, v = _general_linking_model()
    @test failed_checks(
        "follower only (y1 + y2 <= 1)" => throws(ArgumentError, () -> add_linking_constraint!(F, :r, v.y[1] + v.y[2] - 1, :le)),
        "leader only (x + x2 <= 1)" => throws(ArgumentError, () -> add_linking_constraint!(F, :r, v.x + v.x2 - 1, :le)),
        "nothing stored" => isempty(F.data.resources) && isempty(F.data.general_links)) == String[]
end

"""Integer leader variables (y1 <= x3, 2y1 <= 2x3): stored as written, rejected for GBC, accepted for MibS."""
function test_integer_leader_variables()
    checks = Pair{String,Bool}[]
    for (name, func) in (("y1 <= x3", v -> v.y[1] - v.x3), ("2y1 <= 2x3", v -> 2v.y[1] - 2v.x3))
        m, F, v = _general_linking_model()
        add_linking_constraint!(F, :r, func(v), :le)
        codes(s) = [issue.code for issue in check_compatibility(m, s).issues]
        push!(checks, "$(name): stored as written" => isempty(F.data.resources) && length(F.data.general_links) == 1,
                      "$(name): rejected for GBC" => :nonbinary_linking in codes(GBC()),
                      "$(name): accepted for MibS" => !(:nonbinary_linking in codes(MibS())))
    end
    @test failed_checks(checks...) == String[]
end

"""Integer variables with bounds in [0, 1] count as binary: no copies, binary in the compiled copy."""
function test_unit_integer_variables()
    m = JuBiCModel()
    @variable(Upper(m), 0 <= x[1:2] <= 1, Int)
    F = Follower(m, "f")
    @variable(F, 0 <= y[1:2] <= 1, Int)
    add_linking_constraint!(F, :b, y[1] - x[1], :le)       # basic form
    add_linking_constraint!(F, :r, y[2] - x[2], :ge)       # special case
    t, vmap = JuBiC._direct_linking_model(m)
    g = only(t.followers)
    @test failed_checks(
        "basic form stored as linking" => F.data.resources == [:b] && length(F.data.general_links) == 1,
        "accepted for GBC" => !(:nonbinary_linking in [issue.code for issue in check_compatibility(m, GBC()).issues]),
        "linking keys" => Set(g.resources) == Set([:b, (:r, :y_compl_x_compl)]),
        "binary in the compiled copy" => all(is_binary, vcat(all_variables(t.leader), all_variables(g.model))),
        "no copies" => !any(occursin("copy", JuMP.name(u)) for u in all_variables(g.model)),
        "user model unchanged" => !is_binary(x[1]) && is_integer(x[1])) == String[]
end

"""`@linking` accepts the general forms and stores them as written."""
function test_linking_macro_general_forms()
    m = JuBiCModel()
    @variable(Upper(m), x[1:2], Bin)
    F = Follower(m, "f")
    @variable(F, y[1:2], Bin)
    @linking(F, [a in 1:2], 2y[a] == 2x[a])
    t, _ = JuBiC._direct_linking_model(m)
    @test failed_checks(
        "stored as general linking" => isempty(F.data.resources) &&
            [(key, sense) for (key, _, sense) in F.data.general_links] == [(1, :eq), (2, :eq)],
        "stored as written" => F.data.general_links[1][2] == 2y[1] - 2x[1],
        "linking keys after compiling" => Set(only(t.followers).resources) == Set([1, 2, (1, :y_compl_x_compl), (2, :y_compl_x_compl)])) == String[]
end

@testset "Toy model representation" begin test_toy_model_representation() end
@testset "General linking: $(name)" for (name, constraint, keys_expected) in GENERAL_LINKING_CASES
    test_general_linking_case(constraint, keys_expected)
end
@testset "Single-level constraints are rejected" begin test_single_level_constraints_rejected() end
@testset "Integer leader variables" begin test_integer_leader_variables() end
@testset "Integer variables in [0, 1]" begin test_unit_integer_variables() end
@testset "@linking with general forms" begin test_linking_macro_general_forms() end
