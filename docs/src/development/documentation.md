# Building the Documentation

The documentation is built with Documenter.jl from the Markdown sources in
`docs/src/`. The HNDP generator and formulation references are maintained in
`examples/HNDP/NETWORK_GENERATION.md` and `examples/HNDP/HNDP_SOLVER_OVERVIEW.md`
and copied into the site by `docs/make.jl`.

From the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. docs/make.jl
```

Then open `docs/build/index.html`. The build does not run the code examples, so
it needs no Gurobi license. Documenter warnings are treated as errors, for
example broken links or pages missing from the navigation in `docs/make.jl`.

Pushes to `main` and `v0.6` publish the site to <https://vstadnichuk.github.io/JuBiC/>
through the workflow `.github/workflows/documentation.yml`.
