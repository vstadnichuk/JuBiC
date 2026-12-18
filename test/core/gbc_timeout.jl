# GBC with a time limit on a network design instance it does not solve in time.
@isdefined(HNDP_TEST_TIME_LIMIT) || include(joinpath(TEST_ROOT, "..", "examples", "HNDP", "hndp_tests_common.jl"))

@testset "GBC time limit on HNDP" begin hndp_time_limit_test(GBC) end
