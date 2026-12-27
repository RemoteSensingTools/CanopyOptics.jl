# Leaves in clumps that are reached from two directions at once.
@testset "Small clumps" begin
    clumps, sun = SmallClumps(), 0.6
    gain(Ω, view, azimuth) = own_crown_gain(clumps, Ω, sun, view, azimuth)
    @testset "Without clumps, or with independent leaves, there is no gain" begin
        @test gain(1.0, 0.3, 0.2) === 0.0 &&
              own_crown_gain(IndependentLeaves(), 0.4, sun, 0.3, 0.2) === 0.0
        @test ForwardDiff.derivative(Ω -> gain(Ω, 0.3, 0.2), 1.0) == 0
    end
    @testset "It falls with the angle between both ways, by hand" begin
        # p² / 3Ω = 0.36 / 1.2 = 0.3: whole in one direction, a third of it at a right angle.
        @test exp(gain(0.4, sun, 0.0)) ≈ 1.3
        @test exp(own_crown_gain(clumps, 0.4, 1.0, 1e-9, 0.0)) ≈ 1.1
    end
    @testset "However dense the clump, the gain is finite and no more is free to both than to one" begin
        for Ω in (1e-4, 0.05, 0.3), view in (0.05, 0.6, 1.0), azimuth in (0.0, 1.5, π)
            @test isfinite(gain(Ω, view, azimuth)) &&
                  isfinite(ForwardDiff.derivative(x -> gain(x, view, azimuth), Ω))
            @test Ω^2 * exp(gain(Ω, view, azimuth)) <= Ω
        end
    end
end
