using JuBiC, JuMP, Test

function _experiment_model()
    model, _, _ = build_interface_simple_bilevel()
    set_big_m(Follower(model, "Sub0"), a -> 100.0)
    return model, Dict("size" => 2)
end

const _EXPERIMENT_MODELS = [
    "simple" => _experiment_model,
    "broken" => () -> error("factory failed"),
]
const _EXPERIMENT_SOLVERS = [
    "gbc" => GBC(time_limit=60.0, threads_master=1, threads_sub=1),
    "blc" => Dict("solver" => "BlC", "big_m" => "user", "time_limit" => 60.0,
                  "threads_master" => 1, "threads_sub" => 1),
]

@testset "run_experiments" begin
    folder = mktempdir()
    df = run_experiments(_EXPERIMENT_MODELS, _EXPERIMENT_SOLVERS; folder=folder)
    @test size(df, 1) == 4
    @test Set(df.experiment_id) == Set(["simple/gbc", "simple/blc", "broken/gbc", "broken/blc"])
    for row in eachrow(df)
        if row.model == "simple"
            @test row.status == "OPTIMAL"
            @test isapprox(row.objective_value, 1; atol=GBC_TEST_OBJ_ATOL)
            @test row.instance_size == 2
        else
            @test row.status == "OTHER_ERROR"
            @test occursin("factory failed", row.error)
        end
    end
    @test only(df[df.experiment_id .== "simple/blc", :solver_type]) == "BlC"
    @test only(df[df.experiment_id .== "simple/blc", :param_big_m]) == "user"
    @test isfile(joinpath(folder, "batch_summary.csv"))
    @test !isdir(joinpath(folder, "runs", "simple", "gbc"))   # no logs requested

    # resume: all runs are done, nothing is solved again
    df2 = run_experiments(_EXPERIMENT_MODELS, _EXPERIMENT_SOLVERS; folder=folder)
    @test size(df2, 1) == 4

    # fresh start keeps the earlier summary under a new name
    df3 = run_experiments(_EXPERIMENT_MODELS[1:1], _EXPERIMENT_SOLVERS[1:1]; folder=folder, resume=false, write_logs=true)
    @test size(df3, 1) == 1
    @test any(startswith(f, "batch_summary__previous_") for f in readdir(folder))
    @test isdir(joinpath(folder, "runs", "simple", "gbc"))

    @test_throws ArgumentError run_experiments([_experiment_model], _EXPERIMENT_SOLVERS; folder=folder)
    @test_throws ArgumentError run_experiments(_EXPERIMENT_MODELS, ["a" => 1]; folder=folder)
end
