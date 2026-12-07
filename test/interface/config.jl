using JuBiC, Test

@testset "Solver objects" begin
    gbc = GBC()
    @test gbc.time_limit == 3600.0
    @test gbc.partial_decomposition
    @test gbc.pareto == PARETO_OPTIMALITY_ONLY
    @test isnothing(gbc.mip)
    blc = BlC(big_m=:user)
    @test blc.big_m == :user && blc.follower == :auto
    @test JuBiC.solver_name(MibS()) == "MibS"
    @test OutputOptions().format == "lp"
end

@testset "Solver from configuration" begin
    s = solver_from_config(Dict("solver" => "GBC", "time_limit" => 60.0, "pareto" => "Both", "partial_decomposition" => false))
    @test s isa GBC
    @test s.time_limit == 60.0
    @test s.pareto == PARETO_OPTIMALITY_AND_FEASIBILITY
    @test !s.partial_decomposition
    s = solver_from_config(Dict("solver" => "BlC", "big_m" => "user", "follower" => "jump",
        "output" => Dict("format" => "mps", "write_logs" => true)))
    @test s.big_m == :user && s.follower == :jump
    @test s.output.format == "mps" && s.output.write_logs
    @test_throws ArgumentError solver_from_config(Dict("time_limit" => 1.0))
    @test_throws ArgumentError solver_from_config(Dict("solver" => "NoSuchSolver"))
    @test_throws ArgumentError solver_from_config(Dict("solver" => "GBC", "pareto" => "sometimes"))

    register_solver!("GBC-fast", (; kwargs...) -> GBC(; time_limit=1.0, kwargs...))
    @test solver_from_config(Dict("solver" => "GBC-fast")).time_limit == 1.0
end

@testset "Selecting a solver" begin
    model = JuBiCModel()
    @test selected_solver(model) isa GBC
    set_solver(model, BlC())
    @test selected_solver(model) isa BlC
end
