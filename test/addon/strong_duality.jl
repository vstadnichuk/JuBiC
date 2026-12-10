using JuBiC, JuMP, Test
import MathOptInterface as MOI

_sd(; kwargs...) = StrongDuality(; time_limit=60.0, threads=1, kwargs...)

"""The simple bilevel example with both linearizations of the products: optimum 1 at x = (1, 0)."""
function test_strong_duality_simple()
    model, x, y = build_interface_simple_bilevel()
    set_big_m(Follower(model, "Sub0"), a -> 100.0)
    for product in (:indicator, :big_m)
        @test optimize!(model, _sd(product=product)).status == MOI.OPTIMAL
        @test objective_value(model) ≈ 1.0
        @test round.(value(model, x).data) == [1.0, 0.0]
    end
end

"""The facility example (two followers, a leader constraint): optimum 7 at x = (0, 1, 1)."""
function test_strong_duality_facility()
    model, x, y1, y2 = build_interface_facility_example()
    @test optimize!(model, _sd()).status == MOI.OPTIMAL
    @test objective_value(model) ≈ 7.0
    @test round.(value(model, x).data) == [0.0, 1.0, 1.0]
end

@testset "Simple bilevel example" begin test_strong_duality_simple() end
@testset "Facility example" begin test_strong_duality_facility() end
