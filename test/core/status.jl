using JuBiC, JuMP, Test
import MathOptInterface as MOI

@testset "Status labels" begin
    label = JuBiC.status_from_label
    @test label("Optimal") == MOI.OPTIMAL
    @test label("Suboptimal") == MOI.LOCALLY_SOLVED
    @test label("Timelimit") == MOI.TIME_LIMIT
    @test label("Timeout_Submodel") == MOI.TIME_LIMIT
    @test label("Timeout_Subsolver") == MOI.TIME_LIMIT
    @test label("Infeasible") == MOI.INFEASIBLE
    @test label("Infeasible_or_Unbounded") == MOI.INFEASIBLE_OR_UNBOUNDED
    @test label("Dual_Infeasible") == MOI.DUAL_INFEASIBLE
    @test label("Memory_Limit") == MOI.MEMORY_LIMIT
    @test label("Opt_Numerics") == MOI.NUMERICAL_ERROR
    @test label("Timelimit_Numerics") == MOI.NUMERICAL_ERROR
    @test label("Terminate") == MOI.OTHER_ERROR
    @test label("Terminate_MibS") == MOI.OTHER_ERROR
    @test label("NoOptimalSolution") == MOI.OTHER_ERROR
    @test label("something new") == MOI.OTHER_ERROR
end

@testset "Status from RunStats" begin
    stats = JuBiC.RunStats()
    @test termination_status(stats) == MOI.OPTIMIZE_NOT_CALLED
    stats.data["Opt_status"] = "Optimal"
    @test termination_status(stats) == MOI.OPTIMAL
    # an abnormal solver-specific status overrides Opt_status
    stats.data["GBCStatus"] = "Timeout_Submodel"
    @test termination_status(stats) == MOI.TIME_LIMIT
    # BlC only writes BlCStatus when it fails
    blc = JuBiC.RunStats()
    blc.data["BlCStatus"] = "Terminate"
    @test termination_status(blc) == MOI.OTHER_ERROR
    mibs = JuBiC.RunStats()
    mibs.data["MibSStatus"] = "Optimal"
    @test termination_status(mibs) == MOI.OPTIMAL
    mibs.data["MibSStatus"] = "Timeout"
    @test termination_status(mibs) == MOI.TIME_LIMIT
end

@testset "Solutions by status" begin
    @test JuBiC.has_solution(MOI.OPTIMAL)
    @test JuBiC.has_solution(MOI.TIME_LIMIT)
    @test !JuBiC.has_solution(MOI.INFEASIBLE)
    @test !JuBiC.has_solution(MOI.INVALID_MODEL)
end
