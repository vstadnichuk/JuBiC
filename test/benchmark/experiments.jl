using JuBiC, JuMP, Test

"""
`run_experiments` with a working and a broken model (its factory throws), each
solved with GBC (solver object) and BlC (configuration dictionary). The summary
has one row per combination with the status of the run.
"""
function test_run_experiments()
    function simple_model()
        model = interface_model_variant("big_m")
        return model, Dict("size" => 2)
    end
    models = ["simple" => simple_model, "broken" => () -> error("factory failed")]
    solvers = [
        "gbc" => GBC(time_limit=60.0, threads_master=1, threads_sub=1),
        "blc" => Dict("solver" => "BlC", "big_m" => "user", "time_limit" => 60.0, "threads_master" => 1, "threads_sub" => 1),
    ]
    folder = mktempdir()
    run_experiments(models, solvers; folder=folder)

    summary = JuBiC.CSV.read(joinpath(folder, "batch_summary.csv"), JuBiC.DataFrames.DataFrame)
    @test size(summary, 1) == 4
    row(id) = only(eachrow(summary[summary.experiment_id .== id, :]))
    for solver in ("gbc", "blc")
        @test row("simple/$(solver)").status == "OPTIMAL"
        @test isapprox(row("simple/$(solver)").objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
        @test row("simple/$(solver)").instance_size == 2
        @test row("broken/$(solver)").status == "OTHER_ERROR"
        @test occursin("factory failed", row("broken/$(solver)").error)
    end
    @test row("simple/blc").solver_type == "BlC" && row("simple/blc").param_big_m == "user"
end

@testset "Models times solvers" begin test_run_experiments() end
