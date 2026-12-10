using JuBiC, Test

# The two-follower example with two follower workers that separate concurrently.
# integer_obj avoids the known 1e-4 cut-constant drift per follower (see TODO.md, Numerics).
@testset "Two concurrent follower workers" begin
    stats = test_gbc_two_follower(; parallel_subsolvers=2, integer_obj=true)
    @test stats.data["parallel_connector_workers_used"] == 2
end
