import MathOptInterface as MOI
using JuBiC, BilevelJuMP, MibS_jll


function test_mibs()
    # Create a simple bilevel model
    model = BilevelModel()
    @variable(Upper(model), x[1:2], Bin)
    @variable(Lower(model), y[1:2], Bin)

    @constraints(Lower(model), begin
        l1, y[1] <= x[1]
        l2, y[2] <= x[2]
        l3, y[1] >= 1  # somehow using y[1] == 1 does not work
        l4, y[1] <= 1
    end)

    @objective(Upper(model), Min, x[1] - x[2] + 10 * y[2])
    @objective(Lower(model), Min, -y[1] - y[2])

    # Construct the Master and Parameter
    master = MibSMaster(model)
    inst = Instance(master, nothing)
    params = MibSparam(false, logging_folder, JuBiC.RunStats())

    # Solve the instance
    stats = solve_instance!(inst, params)

    @test stats.data["Opt"] ≈ 1
    @test JuBiC.JuMP.termination_status(stats) == MOI.OPTIMAL
end

"""The same example through the Interface: MibS as AddOn solver, and BlC with MibS followers."""
function test_mibs_via_interface()
    model, x, y = build_interface_simple_bilevel()
    result = optimize!(model, MibS(time_limit=60.0))
    @test result.status == MOI.OPTIMAL
    @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)

    result = optimize!(model, BlC(big_m=:auto, follower=:mibs, time_limit=60.0, threads_master=1, threads_sub=1))
    @test result.status == MOI.OPTIMAL
    @test isapprox(objective_value(model), 1; atol=GBC_TEST_OBJ_ATOL)
end

@mibs_testset "MibS direct" test_mibs()
@mibs_testset "MibS via Interface" test_mibs_via_interface()
