import MathOptInterface as MOI
using JuBiC, JuMP, Test

_io_gbc(; kwargs...) = GBC(; time_limit=60.0, threads_master=1, threads_sub=1, integer_objective=true, kwargs...)
const _EXAMPLE2 = joinpath(@__DIR__, "..", "..", "docs", "src", "addon")

_io_link_keys(model) = Set(followers(model)[1].data.resources)

@testset "read_bobilib: general linking with copies" begin
    # follower: y1 <= x1, y2 <= x2, x1 + y2 >= 1; x1 appears in two follower
    # rows of different types (copy), x2 in one direct link
    model = read_bobilib(joinpath(_EXAMPLE2, "example2.mps"), joinpath(_EXAMPLE2, "example2.aux"))
    @test length(followers(model)) == 1
    @test _io_link_keys(model) == Set(["X1", "X1_compl", "X2"])
    @test check_compatibility(model, _io_gbc()).status == COMPATIBLE
    @test optimize!(model, _io_gbc()).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 1.0
    # x = (1, 0) and x = (0, 1) are both optimal
    @test value(model, variable_by_name(model, "X1")) + value(model, variable_by_name(model, "X2")) ≈ 1.0
    @test isnothing(variable_by_name(model, "nonexistent"))
end

function _io_write(dir, name, mps, aux)
    write(joinpath(dir, name * ".mps"), mps)
    write(joinpath(dir, name * ".aux"), aux)
    return joinpath(dir, name * ".mps"), joinpath(dir, name * ".aux")
end

@testset "read_bobilib: complement linking" begin
    # leader min -x + 3y, follower min -y s.t. y + x <= 1: optimum x = 1, y = 0, objective -1
    dir = mktempdir()
    mps = """
    NAME          compl
    ROWS
     N  OBJ
     L  C1
    COLUMNS
        X   OBJ   -1
        X   C1    1
        Y   OBJ   3
        Y   C1    1
    RHS
        rhs C1    1
    BOUNDS
     BV bnd X
     BV bnd Y
    ENDATA
    """
    aux = "@NAME\ncompl\n@MPS\ncompl.mps\n@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\nY -1.\n@VARSEND\n@CONSTRSBEGIN\nC1\n@CONSTRSEND\n"
    model = read_bobilib(_io_write(dir, "compl", mps, aux)...)
    @test _io_link_keys(model) == Set(["X_compl"])
    @test num_variables(followers(model)[1].data.model) == 1         # no copies needed
    @test optimize!(model, _io_gbc()).status == MOI.OPTIMAL
    @test objective_value(model) ≈ -1.0
    @test value(model, variable_by_name(model, "X")) ≈ 1.0
end

@testset "read_bobilib: unsupported and coupling instances" begin
    dir = mktempdir()
    # continuous leader variable in a follower constraint
    mps = """
    NAME          cont
    ROWS
     N  OBJ
     L  C1
    COLUMNS
        X   C1    1
        Y   C1    1
    RHS
        rhs C1    1
    BOUNDS
     UP bnd X 5
     BV bnd Y
    ENDATA
    """
    aux = "@NAME\ncont\n@MPS\ncont.mps\n@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\nY 1.\n@VARSEND\n@CONSTRSBEGIN\nC1\n@CONSTRSEND\n"
    @test_throws JuBiC.UnsupportedInstanceFormatError read_bobilib(_io_write(dir, "cont", mps, aux)...)

    # leader constraint containing a follower variable: read, but incompatible
    mps = replace(mps, "UP bnd X 5" => "BV bnd X")
    aux = "@NAME\ncont\n@MPS\ncont.mps\n@NUMVARS\n1\n@NUMCONSTRS\n0\n@VARSBEGIN\nY 1.\n@VARSEND\n@CONSTRSBEGIN\n@CONSTRSEND\n"
    model = read_bobilib(_io_write(dir, "coupling", mps, aux)...)
    report = check_compatibility(model, _io_gbc())
    @test report.status == INCOMPATIBLE
    @test :coupling_constraint in [i.code for i in report.issues]
    @test_throws ArgumentError write_bobilib(model, "coupling"; folder=dir)
end

@testset "write_bobilib round trip" begin
    dir = mktempdir()
    model, x, y1, y2 = build_interface_facility_example()
    mps_file, aux_file = write_bobilib(model, "facility"; folder=dir)
    @test isfile(mps_file) && isfile(aux_file)
    aux = read(aux_file, String)
    @test occursin("@NUMVARS\n6\n", aux)                      # y1[1:3], y2[1:3]
    @test occursin("@NUMCONSTRS\n8\n", aux)                   # 2 assignment rows + 6 linking rows
    @test occursin("Customer1_y1[1]", aux)

    back = read_bobilib(mps_file, aux_file)
    @test length(followers(back)) == 1                        # followers are aggregated
    @test optimize!(back, _io_gbc()).status == MOI.OPTIMAL
    @test objective_value(back) ≈ 7.0
    @test [value(back, variable_by_name(back, "x[$a]")) for a in 1:3] ≈ [0.0, 1.0, 1.0] atol = 1e-6

    # maximization objectives, bounds and constants
    m = JuBiCModel()
    @variable(Upper(m), z[1:2], Bin)
    @variable(Upper(m), -2 <= w <= 3)
    @variable(Upper(m), v <= 4)
    @constraint(Upper(m), w + v >= -1)
    F = Follower(m, "only")
    @variable(F, u[1:2], Bin)
    @variable(F, 0 <= k <= 10, Int)
    @constraint(F, sum(u) + k <= 5)
    @objective(F, Max, u[1] + 2u[2] + k)
    @linking(F, [a in 1:2], u[a] <= z[a])
    @objective(Upper(m), Max, z[1] - u[2] + w)
    mps_file, aux_file = write_bobilib(m, "bounds"; folder=dir)
    mps_text = read(mps_file, String)
    @test occursin(" MI bnd v", mps_text) && occursin(" UP bnd v 4.0", mps_text)
    @test occursin(" LO bnd w -2.0", mps_text)
    @test occursin(" LI bnd k 0.0", mps_text) && occursin(" UI bnd k 10.0", mps_text)
    back = read_bobilib(mps_file, aux_file)
    @test lower_bound(variable_by_name(back, "w")) == -2.0
    @test !has_lower_bound(variable_by_name(back, "v"))
    @test is_integer(variable_by_name(back, "k"))
    @test objective_sense(Upper(back)) == MOI.MIN_SENSE
    @test objective_function(Follower(back, "Follower")).terms[variable_by_name(back, "u[2]")] ≈ -2.0
end
