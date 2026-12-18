using JuBiC, Documenter

# The detailed HNDP guides have one maintained source beside the example code.
# Copy them into the site at build time and translate repository links for HTML.
const REPO_URL = "https://github.com/vstadnichuk/JuBiC"
const SOURCE_REF = get(ENV, "GITHUB_SHA", "v0.6")
const HNDP_SOURCE = normpath(joinpath(@__DIR__, "..", "examples", "HNDP"))
const HNDP_GENERATED = joinpath(@__DIR__, "src", "generated", "hndp")
mkpath(HNDP_GENERATED)
for (source, target) in [
    ("NETWORK_GENERATION.md", "generators.md"),
]
    text = read(joinpath(HNDP_SOURCE, source), String)
    text = replace(text,
        "](NETWORK_GENERATION.md)" => "](generators.md)",
        "](hndp_generator.jl)" => "]($(REPO_URL)/blob/$(SOURCE_REF)/examples/HNDP/hndp_generator.jl)",
        "](hndp_network_generation.jl)" =>"]($(REPO_URL)/blob/$(SOURCE_REF)/examples/HNDP/hndp_network_generation.jl)",
        "](hndp_model_generation.jl)" => "]($(REPO_URL)/blob/$(SOURCE_REF)/examples/HNDP/hndp_model_generation.jl)",
        "](../../src/solvers/solver_parameters.jl)" => "]($(REPO_URL)/blob/$(SOURCE_REF)/src/solvers/solver_parameters.jl)",
    )
    metadata = "```@meta\nEditURL = \"$(REPO_URL)/blob/$(SOURCE_REF)/examples/HNDP/$(source)\"\n```\n\n"
    write(joinpath(HNDP_GENERATED, target), metadata * text)
end
for name in ("hndp_experiments_example.json",)
    cp(joinpath(HNDP_SOURCE, name), joinpath(HNDP_GENERATED, name); force=true)
end

makedocs(
    sitename = "JuBiC",
    root = @__DIR__,
    build = get(ENV, "JUBIC_DOCS_BUILD", "build"),
    modules = [JuBiC],
    checkdocs = :none,
    doctest = false,
    warnonly = false,
    remotes = nothing,
    clean = true,
    format = Documenter.HTML(
        collapselevel = 1,
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://vstadnichuk.github.io/JuBiC/",
        edit_link = nothing,
        repolink = "https://github.com/vstadnichuk/JuBiC",
    ),
    pages = [
        "Home" => "index.md",
        "Interface" => [
            "Getting Started" => "interface/getting_started.md",
            "Solvers" => "interface/solvers.md",
            "Syntax" => [
                "Models and Levels" => "interface/models.md",
                "Variables, Constraints, and Objectives" => "interface/modeling.md",
                "Linking" => "interface/linking.md",
                "Transformation of Linking Constraints" => "interface/linking_transformation.md",
                "Coupling Constraints" => "interface/coupling.md",
                "Big-M Values" => "interface/big_m.md",
                "Parameters" => "interface/parameters.md",
                "Parallelization" => "interface/parallelization.md",
                "Custom Subsolvers" => "interface/custom_subsolvers.md",
                "Solving and Results" => "interface/results.md",
            ],
            "File Input and Output" => "interface/io.md",
            "Conversion to BilevelJuMP" => "interface/bileveljump.md",
            "Running Large-Scale Experiments" => "interface/experiments.md",
            "API Reference" => "interface/api.md",
        ],
        "Core" => [
            "Introduction" => "core/index.md",
            "Overview: Instances and Subsolvers" => "core/overview.md",
            "Expert API: Building Instances by Hand" => "core/expert_api.md",
            "Solvers" => [
                "Generalized Benders Cuts (GBC)" => "core/gbc.md",
                "Benders-like Cuts (BlC)" => "core/blc.md",
                "BlC with Lagrangian Coefficients (BlCLag)" => "core/blc_lag.md",
                "Benders Subproblem Decomposition (BVH)" => "core/bvh.md",
            ],
            "Connector LP" => [
                "Connector LP Framework" => "core/connector/index.md",
                "Dual Connector" => "core/connector/dual.md",
                "Primal Connector" => "core/connector/primal.md",
                "Combinatorial Connector" => "core/connector/combinatorial.md",
            ],
            "Follower Subsolvers" => [
                "Abstract Subsolver Interface" => "core/subsolvers.md",
                "SubSolverJuMP" => "core/subsolver_jump.md",
                "SubSolverBlCJuMP" => "core/subsolver_blc_jump.md",
                "AStarSolver" => "core/astar.md",
            ],
            "Custom (Sub)Solvers" => "core/extending.md",
            "Example: Facility Problem" => "core/example_small.md",
            "Numerics and Status Codes" => "core/numerics_and_status.md",
            "API Reference" => "core/api.md",
        ],
        "AddOn" => [
            "Introduction" => "addon/index.md",
            "MibS Wrapper" => "addon/mibs.md",
            "SubSolverMiBS" => "addon/subsolver_mibs.md",
            "Compact MIP Wrapper" => "addon/mip.md",
            "Reading MibS Input Files" => "addon/mps_aux_input.md",
        ],
        "Benchmark" => [
            "Batch Experiments" => "benchmark/index.md",
            "Collected Statistics" => "benchmark/statistics.md",
        ],
        "Networks" => [
            "Introduction" => "networks/index.md",
            "Bilevel Network Design" => "networks/motivation.md",
            "Network Instance Generation" => "networks/instances.md",
            "Network Instance Parameters" => "generated/hndp/generators.md",
            "Models and Formulations" => "networks/solvers.md",
            "A* Routing Subsolver" => "networks/astar_tutorial.md",
            "Batch Experiments" => "networks/experiments.md",
        ],
        "Tests" => "tests/index.md",
    ]
)
