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

@testset "Crowns of a known size" begin
    upright, round_ones = CrownSize(width = 3, depth = 9), CrownSize(width = 4, depth = 4)
    @testset "Values worked out by hand" begin
        # Overhead the way through a crown of 3 by 9 is √7 times that at 60°.
        @test clumping_towards(upright, 0.6, 1.0).index ≈ 0.6 / (0.6 + 0.4 * sqrt(7))
        # Round crowns have one index and the true angle, as small clumps.
        @test own_crown_gain(round_ones, 0.4, 0.6, 0.3, 1.0) ≈
              own_crown_gain(SmallClumps(), 0.4, 0.6, 0.3, 1.0)
        @test crown_top_gain(round_ones, 0.6, 0.8, 0.5, 10.0) ≈ 0.44 * 0.4 * 0.4
        # Sun overhead, view at 45°: tan(ξ/2) = √2 - 1, ways of 1/2 and √2/2 radii per height.
        apart = 2 * (sqrt(2) - 1) * sqrt(sqrt(2) / 4) / 1.5
        above(from) = (; lai = 2.0, k_s = 0.5, k_o = 0.7, from, height = 10.0)
        gain(from) = other_crowns_gain(round_ones, 0.6, above(from), 1.0, sqrt(0.5), 0.0)
        whole = 2 * 0.6 * sqrt(0.35) * 2 * 0.4 * (1 - 0.4 / 3)
        @test gain(3.0) ≈ whole * exp(-3apart) * (1 - exp(-10apart)) / (10apart)
        # In one direction it does not fade, and a dense crown is met once, not less.
        @test other_crowns_gain(round_ones, 0.1, (; above(3.0)..., k_o = 0.5), 0.7, 0.7, 0.0) ≈ 0.1
    end
    @testset "Derivatives by the index are those of small steps, also at 1" begin
        above = (; lai = 3.0, k_s = 0.6, k_o = 1.2, from = 1.0, height = 8.0)
        all_gains(Ω) =
            own_crown_gain(upright, Ω, 0.9, 0.4, 0.5) +
            crown_top_gain(upright, Ω, 0.9, 0.4, 20.0) +
            other_crowns_gain(upright, Ω, above, 0.9, 0.4, 0.5)
        @test all_gains(1.0) == 0
        for Ω in (0.05, 0.5, 1.0)
            h = 1e-5Ω
            slope = (3all_gains(Ω) - 4all_gains(Ω - h) + all_gains(Ω - 2h)) / 2h
            @test ForwardDiff.derivative(all_gains, Ω) ≈ slope rtol = 1e-5
        end
    end
    @test_throws ArgumentError CrownSize(width = 0, depth = 3)
end
