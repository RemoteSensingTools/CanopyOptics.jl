using LinearAlgebra
using ForwardDiff

_relerr(A, B) = norm(A .- B) / max(norm(B), eps(Float64))

# Leaf normals isotropic over the hemisphere: density sin(θ) with θ = πu/2.
struct SineLaw <: CanopyOptics.Distributions.ContinuousUnivariateDistribution end
CanopyOptics.Distributions.pdf(::SineLaw, u::Real) = oftype(float(u), π / 2) * sin(oftype(float(u), π / 2) * u)
CanopyOptics.Distributions.cdf(::SineLaw, u::Real) = 2 * sin(oftype(float(u), π / 4) * u)^2

# A clumping model of another form: linear in the zenith cosine.
struct LinearTestClumping{FT} <: AbstractClumping{FT}
    overhead::FT
    slope::FT
end
CanopyOptics.clumping_index(c::LinearTestClumping, μ::Real) = c.overhead + c.slope * (1 - μ)

@testset "CanopyOptics" begin
    @testset "Public canopy API exports" begin
        LD = spherical_leaves()
        @test LD isa AbstractLeafDistribution
        @test G([0.5], LD)[1] > 0
        @test planophile_leaves2() isa LeafDistribution
    end

    @info "Testing spherical leaf G factor calculation ...";
    @testset "G function" begin
        for FT in [Float32, Float64]
            μ, w = CanopyOptics.gauleg(10, FT(0.0), FT(1.0));
            LD = CanopyOptics.spherical_leaves(FT)
            G = CanopyOptics.G(μ, LD)
            @test eltype(G) == FT
            @test CanopyOptics.G(-μ, LD) ≈ G
            # The common default leaf quadrature is accurate to about
            # 1.3e-3 for this 10-point μ grid.
            tol = FT == Float32 ? FT(2e-3) : FT(1.5e-3)
            @test all(abs.(G .- FT(0.5)) .< tol)
            # Integration over leaf angle, over its cosine, and over all leaf directions agree.
            for LD in (CanopyOptics.uniform_leaves(FT), CanopyOptics.erectophile_leaves(FT))
                @test CanopyOptics.G2(μ, LD) ≈ CanopyOptics.G(μ, LD) rtol = 1e-2
                @test CanopyOptics.bfG(μ, LD) ≈ CanopyOptics.G(μ, LD) rtol = 1e-2
            end
        end
    end

    @testset "PROSPECT refl and gradient" begin
        function test_prospect(θ::AbstractVector{T}) where {T}
            opti = LeafOpticalProperties((400.0:1.0:2500.0))
            leaf = LeafProspectProProperties{T}(Ccab = θ[1], Ccar = θ[2], Canth = θ[3])
            _, R = prospect(leaf, opti)
            return R
        end
        refl = test_prospect([40.0, 8.0, 4.0])
        @test all(refl .>= 0)
        @test all(refl .<= 1)
        jac = ForwardDiff.jacobian(test_prospect, [40.0, 8.0, 4.0])
        @test all(isfinite.(jac))
        # Increasing pigments decreases reflectance in visible.
        @test all(jac[1:100, :] .<= 0)
        # ...but has no effect in the SWIR.
        @test all(jac[(end - 100):end, :] .== 0)
    end

    @testset "BiLambertian Z-matrices" begin
        μ, w = CanopyOptics.gauleg(10, 0.0, 1.0)
        LD = CanopyOptics.spherical_leaves()
        mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.1, T = 0.05)
        Z⁺⁺, Z⁻⁺ = CanopyOptics.compute_Z_matrices(mod, μ, LD, 0)
        @test all(Z⁺⁺ .>= 0)
        @test all(Z⁻⁺ .>= 0)
        @test all(isfinite.(Z⁺⁺))
        @test all(isfinite.(Z⁻⁺))

        Z⁺⁺_m1, Z⁻⁺_m1 = CanopyOptics.compute_Z_matrices(mod, μ, LD, 1)
        Z⁺⁺_a1, Z⁻⁺_a1 = CanopyOptics.compute_Z_matrices_aniso(mod, μ, LD, 1)
        @test Z⁺⁺_m1 == Z⁺⁺_a1
        @test Z⁻⁺_m1 == Z⁻⁺_a1

        Z⁺⁺_stack, Z⁻⁺_stack = CanopyOptics.compute_Z_matrices(mod, μ, LD, 0:2)
        @test Z⁺⁺_stack[:, :, 2] == Z⁺⁺_m1
        @test Z⁻⁺_stack[:, :, 2] == Z⁻⁺_m1
        @test_throws ArgumentError CanopyOptics.compute_Z_matrices(mod, μ, LD, -1:1)
        @test_throws ArgumentError CanopyOptics.compute_Z_matrices(mod, μ, LD, 2:1)
    end

    @testset "Canopy quadrature controls" begin
        quad = CanopyOptics.CanopyQuadrature(n_leaf = 32, n_azimuth = 12)
        @test quad.n_leaf == 32
        @test quad.n_azimuth == 12
        @test CanopyOptics.CanopyQuadrature(nQuad = 7) == CanopyOptics.CanopyQuadrature(7, 7)
        @test_throws ArgumentError CanopyOptics.CanopyQuadrature(n_leaf = 0)
        @test_throws ArgumentError CanopyOptics.CanopyQuadrature(n_azimuth = 0)

        diffuse = CanopyOptics.BiLambertianCanopyScattering(R = 0.4, T = 0.2, nQuad = 32)
        specular = CanopyOptics.SpecularCanopyScattering(nᵣ = 1.5, κ = 0.2, nQuad = 12)
        @test !hasproperty(diffuse, :nQuad)
        @test !hasproperty(specular, :nQuad)
    end

    @testset "Canopy clumping models" begin
        μ = [0.2, 0.6, 1.0]
        G = [0.45, 0.50, 0.55]

        no_clumping = CanopyOptics.NoClumping()
        @test CanopyOptics.clumping_index(no_clumping, μ) == ones(length(μ))
        @test CanopyOptics.effective_G(no_clumping, G, μ) == G

        constant = CanopyOptics.ConstantClumping(Ω = 0.7)
        @test CanopyOptics.clumping_index(constant, μ) == fill(0.7, length(μ))
        @test CanopyOptics.effective_G(constant, G, μ) == 0.7 .* G

        angular = CanopyOptics.EmpiricalDirectionalClumping(Ω₀ = 0.7, c = 2.0, e = 2.0)
        @test (CanopyOptics.ChenLeblancClumping(Ω₀ = 0.7, c = 2.0, e = 2.0) isa
               CanopyOptics.EmpiricalDirectionalClumping)
        Ω = CanopyOptics.clumping_index(angular, [1.0, 0.5, 0.0])
        @test Ω[1] ≈ 0.7
        @test Ω[1] < Ω[2] < Ω[3] <= 1
        @test CanopyOptics.clumping_index(angular, -0.5) ≈
              CanopyOptics.clumping_index(angular, 0.5)

        μ_grad = [0.2, 0.6, 0.9]
        G_grad = [0.45, 0.50, 0.55]
        clumping_sum(x) = begin
            model = CanopyOptics.ChenLeblancClumping(Ω₀ = x[1], c = x[2], e = x[3])
            sum(CanopyOptics.effective_G(model, G_grad, μ_grad))
        end
        @test all(isfinite, ForwardDiff.gradient(clumping_sum, [0.7, 2.0, 2.0]))
        # Overhead the index is Ω₀, whatever the shape.
        overhead(x) = clumping_index(EmpiricalDirectionalClumping(x...), 1.0)
        @test ForwardDiff.gradient(overhead, [0.7, 2.0, 2.0]) ≈ [1, 0, 0]

        # Effective leaf area by Miller's integral of -ln P, here on a fine midpoint grid.
        for lad in (spherical_leaves(), erectophile_leaves(), planophile_leaves())
            n, L = 20_000, 3.0
            θ = ((1:n) .- 0.5) .* (π / 2 / n)
            K = CanopyOptics.effective_G(angular, CanopyOptics.G(cos.(θ), lad), cos.(θ)) ./ cos.(θ)
            L_effective = 2 * sum(@. K * L * cos(θ) * sin(θ)) * (π / 2 / n)
            @test hemispheric_clumping(angular, lad) ≈ L_effective / L rtol = 2e-4
        end
        # Pinty et al. (2006): Ω = a + b (1 - μ) and spherical leaves give the value at 60°.
        @test hemispheric_clumping(LinearTestClumping(0.6, 0.3), μ -> 0.5) ≈ 0.6 + 0.3 / 2
        @test hemispheric_clumping(constant, μ -> 0.5) === 0.7
        @test hemispheric_clumping(NoClumping{Float32}(), μ -> 0.5f0) === 1.0f0
        @test hemispheric_clumping(EmpiricalDirectionalClumping{Float32}(), spherical_leaves(Float32)) isa Float32
        mean_index(Ω₀) = hemispheric_clumping(EmpiricalDirectionalClumping(; Ω₀), μ -> 0.5)
        @test ForwardDiff.derivative(mean_index, 0.7) ≈
              (mean_index(0.7 + 1e-5) - mean_index(0.7 - 1e-5)) / 2e-5 rtol = 1e-7

        @testset "Within-clump scattering ($FT)" for FT in (Float32, Float64)
            tol = 32 * eps(FT)
            cases = (
                (FT(0.10), FT(0.05)),
                (FT(0.45), FT(0.35)),
                (FT(0.03), zero(FT)),
                (zero(FT), zero(FT)),
                (FT(0.60), FT(0.40)),
                (one(FT), zero(FT)),
                (zero(FT), one(FT)),
            )

            # Ω_d = 1 is bit-identical to single-hit (ω, δ, 1).
            for (ρ, τ) in cases
                s = @inferred clump_scattering(ρ, τ, one(FT))
                @test s.ω_e === ρ + τ
                @test s.δ_e === τ - ρ
                @test s.escape === one(FT)
            end

            # Exact Smolander & Stenberg (2003) / Stenberg (2007) relations across Ω_d.
            for (ρ, τ) in cases[1:3], Ω in FT.((0.0, 0.3, 0.7, 0.95))
                s = @inferred clump_scattering(ρ, τ, Ω)
                ω, δ, p = ρ + τ, τ - ρ, one(FT) - Ω
                f = inv(one(FT) - p * ω)
                g = inv(one(FT) - p * δ)
                @test s.escape ≈ Ω * f rtol = tol atol = tol
                @test s.ω_e ≈ Ω * ω * f rtol = tol atol = tol
                @test s.δ_e ≈ Ω * δ * g rtol = tol atol = tol
                @test one(FT) - s.ω_e ≈ (one(FT) - ω) * f rtol = tol atol = tol
            end

            # Black leaves: ω_e = δ_e = 0, escape = Ω_d.
            for Ω in FT.((0.0, 0.3, 0.7, 1.0))
                s = clump_scattering(zero(FT), zero(FT), Ω)
                @test s.ω_e === zero(FT)
                @test s.δ_e === zero(FT)
                @test s.escape === Ω
            end

            # White leaves (ω = 1): ω_e = escape = 1, including very small Ω_d.
            small_Ω = FT === Float32 ? FT(1e-5) : FT(1e-10)
            for (ρ, τ) in ((FT(0.60), FT(0.40)), (one(FT), zero(FT)), (zero(FT), one(FT)))
                for Ω in (small_Ω, FT(0.3), FT(0.7), one(FT))
                    s = clump_scattering(ρ, τ, Ω)
                    @test s.ω_e === one(FT)
                    @test s.escape === one(FT)
                end
            end
            @test clump_scattering(zero(FT), one(FT), small_Ω).δ_e === one(FT)
            @test clump_scattering(one(FT), zero(FT), FT(0.7)).δ_e ≈ -FT(0.7) / (FT(2) - FT(0.7)) rtol = tol

            # Invalid domain inputs throw ArgumentError.
            @test_throws ArgumentError clump_scattering(-FT(0.01), FT(0.1), FT(0.7))
            @test_throws ArgumentError clump_scattering(FT(0.1), -FT(0.01), FT(0.7))
            @test_throws ArgumentError clump_scattering(FT(0.6), FT(0.5), FT(0.7))
            @test_throws ArgumentError clump_scattering(FT(0.1), FT(0.1), -FT(0.1))
            @test_throws ArgumentError clump_scattering(FT(0.1), FT(0.1), FT(1.1))
            @test_throws ArgumentError clump_scattering(FT(0.6), FT(0.4), zero(FT))
            @test_throws ArgumentError clump_scattering(FT(NaN), FT(0.1), FT(0.7))
            @test_throws ArgumentError clump_scattering(FT(0.1), FT(0.1), FT(Inf))

            # Public recollision_denominator: exact 1 at Ω = 1 and cancellation-free near x = 1.
            for x in FT.((-0.8, 0.2, 0.8, 1.0))
                @test (@inferred CanopyOptics.recollision_denominator(x, one(FT))) === one(FT)
            end
            tiny = FT === Float32 ? FT(1e-6) : FT(1e-12)
            @test CanopyOptics.recollision_denominator(one(FT) - tiny, tiny, zero(FT)) === tiny
            @test CanopyOptics.recollision_denominator(one(FT), zero(FT), small_Ω) === small_Ω

            # Zero allocation in scalar kernel.
            alloc_cs(ρ, τ, Ω) = @allocated clump_scattering(ρ, τ, Ω)
            alloc_cs(FT(0.45), FT(0.35), FT(0.7))
            @test alloc_cs(FT(0.45), FT(0.35), FT(0.7)) == 0
        end

        @testset "Within-clump scattering ForwardDiff" begin
            # Interior, Ω_d = 1, Ω_d = 0 (ω < 1), black leaves, and white leaves (Ω_d > 0).
            ad_points = (
                (0.10, 0.05, 0.7),
                (0.45, 0.35, 0.6),
                (0.45, 0.35, 1.0),
                (0.45, 0.35, 0.0),
                (0.0, 0.0, 0.7),
                (0.60, 0.40, 0.7),
            )
            for (ρ, τ, Ω) in ad_points
                ω, δ, p = ρ + τ, τ - ρ, 1.0 - Ω
                f = 1.0 / (1.0 - p * ω)
                g = 1.0 / (1.0 - p * δ)
                dωe = ForwardDiff.gradient(x -> clump_scattering(x[1], x[2], x[3]).ω_e, [ρ, τ, Ω])
                dδe = ForwardDiff.gradient(x -> clump_scattering(x[1], x[2], x[3]).δ_e, [ρ, τ, Ω])
                desc = ForwardDiff.gradient(x -> clump_scattering(x[1], x[2], x[3]).escape, [ρ, τ, Ω])
                @test dωe ≈ [Ω * f^2, Ω * f^2, ω * (1.0 - ω) * f^2] rtol = 1e-13 atol = 1e-14
                @test dδe ≈ [-Ω * g^2, Ω * g^2, δ * (1.0 - δ) * g^2] rtol = 1e-13 atol = 1e-14
                @test desc ≈ [Ω * p * f^2, Ω * p * f^2, (1.0 - ω) * f^2] rtol = 1e-13 atol = 1e-14
            end
            # Non-finite dual partials are rejected.
            @test_throws ArgumentError clump_scattering(ForwardDiff.Dual(0.2, NaN), 0.1, 0.7)
        end
    end

    @testset "Canopy hotspot correction" begin
        FT = Float64
        k_s = FT(0.5) / FT(0.7)
        k_o = FT(0.5) / FT(0.7)
        L = FT(2)

        no_hotspot = CanopyOptics.NoHotSpot()
        base = exp(-(k_s + k_o) * L)
        @test CanopyOptics.joint_gap_probability(
            no_hotspot, k_s, k_o, 0.7, 0.7, 0.0, L) ≈ base

        disabled = CanopyOptics.KuuskHotSpot(h = 0.0)
        @test CanopyOptics.hotspot_correction(
            disabled, k_s, k_o, 0.7, 0.7, 0.0, L) ≈ 1

        hotspot = CanopyOptics.KuuskHotSpot(h = 0.1)
        exact_backscatter = CanopyOptics.joint_gap_probability(
            hotspot, k_s, k_o, 0.7, 0.7, 0.0, L)
        @test exact_backscatter ≈ exp(-k_s * L)

        near = CanopyOptics.hotspot_correction(
            hotspot, k_s, k_o, 0.7, 0.7, 0.0, L)
        far = CanopyOptics.hotspot_correction(
            hotspot, k_s, k_o, 0.7, 0.4, π, L)
        @test near > far > 1

        # Same sunlit and visible ground as 4SAIL after the documented conversion of sizes.
        s, LAI = 0.1, 4.0
        g = CanopyOptics.FourSAILGeometry(CanopyOptics.spherical_leaves();
                                          sza_deg = 50.0, vza_deg = 30.0, raa_deg = 20.0)
        same_width = CanopyOptics.view_hotspot(CanopyOptics.LeafSizeHotSpot(s), g, LAI)
        @test CanopyOptics.joint_gap_probability(
            same_width, g.ks, g.ko, g.μs, g.μo, g.dϕ, LAI) ≈
              first(CanopyOptics._foursail_hotspot(LAI, s, exp(-g.ks * LAI), g.ks, g.ko, g.dso))

        @test CanopyOptics.canopy_extinction(0.5f0, 0.25f0) === 2.0f0

        hs_sum(x) = begin
            model = CanopyOptics.KuuskHotSpot(h = x[1])
            CanopyOptics.joint_gap_probability(model, k_s, k_o, 0.7, 0.5, 0.2, L)
        end
        @test isfinite(ForwardDiff.derivative(h -> hs_sum([h]), 0.1))
    end

    @testset "FourSAIL batched kernel" begin
        geom = CanopyOptics.FourSAILGeometry(CanopyOptics.spherical_leaves();
                                             sza_deg = 30.0,
                                             vza_deg = 20.0,
                                             raa_deg = 40.0)
        leaf_R = [0.04, 0.45, 0.30]
        leaf_T = [0.01, 0.40, 0.25]
        soil_R = [0.02, 0.10, 0.30]

        result = CanopyOptics.foursail(leaf_R, leaf_T, soil_R, geom, 3.0;
                                       hotspot = 0.02)
        @test all(isfinite.(result.rsot))
        @test all(0 .<= result.rsot .<= 1)
        @test all(0 .<= result.rddt .<= 1)
        @test result.rsot[2] > result.rsot[1]
        @test result.rsot ≈ result.rsost .+ result.rsodt
        @test all(result.rsos .<= result.rsost)

        scalar = CanopyOptics.foursail(leaf_R[2], leaf_T[2], soil_R[2], geom, 3.0;
                                       hotspot = 0.02)
        @test scalar.rsot ≈ result.rsot[2]
        @test scalar.rddt ≈ result.rddt[2]
        @test scalar.rsost ≈ result.rsost[2]
        @test scalar.rsodt ≈ result.rsodt[2]

        bare = CanopyOptics.foursail(leaf_R, leaf_T, soil_R, geom, 0.0)
        @test bare.rsot ≈ soil_R
        @test bare.rddt ≈ soil_R
        @test bare.taus ≈ ones(length(soil_R))
        @test bare.rsost ≈ soil_R
        @test bare.rsodt ≈ zeros(length(soil_R))

        out = CanopyOptics.FourSAILResult(similar(leaf_R), similar(leaf_R),
                                          similar(leaf_R), similar(leaf_R),
                                          similar(leaf_R))
        CanopyOptics.foursail!(out, leaf_R, leaf_T, 0.1, geom, 3.0)
        @test all(isfinite.(out.rsot))

        vza = [0.0, 20.0, 40.0]
        raa = [0.0, 40.0, 120.0]
        geoms = CanopyOptics.FourSAILGeometrySet(CanopyOptics.spherical_leaves();
                                                 sza_deg = 30.0,
                                                 vza_deg = vza,
                                                 raa_deg = raa)
        phase = CanopyOptics.foursail(leaf_R, leaf_T, soil_R, geoms, 3.0;
                                      hotspot = 0.02)
        @test size(phase.rsot) == (length(leaf_R), length(vza))
        @test all(isfinite.(phase.rsot))
        @test phase.rsot[:, 2] ≈ result.rsot

        single = CanopyOptics.foursail(leaf_R, leaf_T, soil_R, geoms, 3.0;
                                       hotspot = 0.02, mode = :single)
        @test size(single.rsot) == size(phase.rsot)
        @test all(isfinite.(single.rsot))
        @test all(single.rddt .== 0)
        @test all(single.taus .<= 1)
        @test single.rsot ≈ single.rsost
        @test all(single.rsodt .== 0)
        @test phase.rsost ≈ single.rsot

        batched_sum(x) = begin
            r = CanopyOptics.foursail([x[1], x[3]], [x[2], x[4]], 0.1,
                                      geom, 3.0; hotspot = 0.02)
            sum(r.rsot)
        end
        @test all(isfinite, ForwardDiff.gradient(batched_sum, [0.04, 0.01, 0.45, 0.40]))

        # Conservative-leaf singularity (ρ + τ = 1): the m → 0, rinf → 1
        # limit. Without the cbrt(eps) floor on m we get NaN; with it,
        # the (0.5, 0.5) result must match the well-defined ρ + τ → 1⁻
        # limit to several digits.
        for (r, t) in ((1.0, 0.0), (0.5, 0.5), (0.0, 1.0), (0.6, 0.4))
            cons = CanopyOptics.foursail(r, t, 0.2, geom, 3.0)
            @test isfinite(cons.rsot)
            @test isfinite(cons.rddt)
            @test isfinite(cons.taus)
        end
        # Continuity check vs. the ρ + τ → 1⁻ limit, sampled at 1 - 1e-5.
        cons_lim = CanopyOptics.foursail(0.5 - 5e-6, 0.5 - 5e-6, 0.2, geom, 3.0)
        cons_at1 = CanopyOptics.foursail(0.5,        0.5,        0.2, geom, 3.0)
        @test cons_at1.rsot ≈ cons_lim.rsot rtol=1e-3
        @test cons_at1.rddt ≈ cons_lim.rddt rtol=1e-3

        if isdefined(Main, :CUDA) && Main.CUDA.functional()
            geom32 = CanopyOptics.FourSAILGeometry(CanopyOptics.spherical_leaves(Float32);
                                                   sza_deg = 30.0f0,
                                                   vza_deg = 20.0f0,
                                                   raa_deg = 40.0f0)
            leaf_R32 = Float32.(leaf_R)
            leaf_T32 = Float32.(leaf_T)
            soil_R32 = Float32.(soil_R)
            cpu32 = CanopyOptics.foursail(leaf_R32, leaf_T32, soil_R32, geom32,
                                          3.0f0; hotspot = 0.02f0)
            gpu32 = CanopyOptics.foursail(Main.CUDA.CuArray(leaf_R32),
                                          Main.CUDA.CuArray(leaf_T32),
                                          Main.CUDA.CuArray(soil_R32),
                                          geom32, 3.0f0; hotspot = 0.02f0)
            @test Array(gpu32.rsot) ≈ cpu32.rsot rtol = 5f-5
            @test Array(gpu32.rddt) ≈ cpu32.rddt rtol = 5f-5

            geoms32 = CanopyOptics.FourSAILGeometrySet(CanopyOptics.spherical_leaves(Float32);
                                                       sza_deg = 30.0f0,
                                                       vza_deg = Float32.(vza),
                                                       raa_deg = Float32.(raa))
            cpu_phase32 = CanopyOptics.foursail(leaf_R32, leaf_T32, soil_R32,
                                                geoms32, 3.0f0;
                                                hotspot = 0.02f0, mode = :single)
            gpu_phase32 = CanopyOptics.foursail(Main.CUDA.CuArray(leaf_R32),
                                                Main.CUDA.CuArray(leaf_T32),
                                                Main.CUDA.CuArray(soil_R32),
                                                geoms32, 3.0f0;
                                                hotspot = 0.02f0, mode = :single)
            @test Array(gpu_phase32.rsot) ≈ cpu_phase32.rsot rtol = 5f-5
        end
    end

    @testset "Specular compute_reflection symmetry and getSpecularΩ geometry" begin
        mod = CanopyOptics.SpecularCanopyScattering(nᵣ = 1.5, κ = 0.2)
        LD = CanopyOptics.spherical_leaves()
        for (μ1, ϕ1, μ2, ϕ2) in (
            (0.7, 0.0, 0.5, 0.0),
            (0.72, 0.35, -0.48, 2.15),
            (-0.63, 4.10, 0.41, 1.05),
            (0.85, 5.50, 0.30, 0.40),
        )
            Ωᵢ = CanopyOptics.DirectionCosine(μ1, ϕ1)
            Ωₒ = CanopyOptics.DirectionCosine(μ2, ϕ2)
            fᵢₒ = CanopyOptics.compute_reflection(mod, Ωᵢ, Ωₒ, LD)
            fₒᵢ = CanopyOptics.compute_reflection(mod, Ωₒ, Ωᵢ, LD)
            @test isapprox(fᵢₒ, fₒᵢ; rtol = 1e-12, atol = 1e-14)
            @test fᵢₒ >= 0
        end

        # Verify getSpecularΩ bisector & antipodal orthogonality (both μ1 > 0 and μ1 < 0) + Dual safety
        for FT in (Float32, Float64)
            tol = 32 * eps(FT)
            for (μ1, ϕ1) in ((FT(0.6), FT(0.7)), (FT(-0.6), FT(2.3)), (one(FT), zero(FT)), (-one(FT), FT(1.1)))
                Ω1 = CanopyOptics.DirectionCosine(μ1, ϕ1)
                # Collinear (Ω2 == Ω1): α == 0
                Ωstar_same, α_same = CanopyOptics.getSpecularΩ(Ω1, Ω1)
                @test abs(α_same) <= tol
                @test isapprox(Ωstar_same.μ, Ω1.μ; atol = tol)
                # Antipodal (Ω2 == -Ω1): α == π/2 and unit normal is orthogonal to Ω1
                Ω_anti = CanopyOptics.DirectionCosine(-μ1, Base.mod(ϕ1 + FT(π), FT(2π)))
                Ωstar_anti, α_anti = CanopyOptics.getSpecularΩ(Ω1, Ω_anti)
                @test isapprox(α_anti, FT(π) / FT(2); atol = tol)
                c1 = CanopyOptics._cartesian(Ω1)
                cn = CanopyOptics._cartesian(Ωstar_anti)
                @test isapprox(norm(cn), one(FT); atol = tol)
                @test abs(dot(c1, cn)) <= tol
            end
        end

        # A perfect mirror on leaves with isotropic normals scatters isotropically without loss,
        # also with sun and view both vertical, where only horizontal leaves reflect.
        for FT in (Float32, Float64)
            isotropic = CanopyOptics.LeafDistribution(SineLaw(), FT(2) / FT(π))
            mirror = CanopyOptics.SpecularCanopyScattering(FT(1e8), zero(FT))
            μ, w = CanopyOptics.gauleg(8, zero(FT), one(FT))
            Zpp, Zmp = CanopyOptics.compute_Z_matrices(mirror, [μ; one(FT)], isotropic, 0)
            @test all(isapprox.(Zpp[1:8, :], 1; rtol = 1e-3)) && all(isapprox.(Zmp, 1; rtol = 1e-3))
            @test all(isapprox.((Zpp .+ Zmp)[1:8, :]' * w, 2; rtol = 1e-3))
        end

        # Horizontal leaves: derivative with respect to a parameter of the leaf law.
        up(β) = CanopyOptics.compute_reflection(mod, CanopyOptics.DirectionCosine(1.0, 0.0),
            CanopyOptics.DirectionCosine(1.0, 0.0), CanopyOptics.beta_leaves(one(β) * 1.2, β))
        @test ForwardDiff.derivative(up, 2.5) ≈ (up(2.501) - up(2.499)) / 0.002 rtol = 1e-5

        # ForwardDiff safety right at |μ| = 1 and collinear ray pairs
        d_col = ForwardDiff.derivative(0.0) do δ
            Ωa = CanopyOptics.DirectionCosine(one(δ), zero(δ))
            Ωb = CanopyOptics.DirectionCosine(cos(δ), one(δ) * 0.4)
            _, α = CanopyOptics.getSpecularΩ(Ωa, Ωb)
            cos(α)
        end
        @test isfinite(d_col)
    end

    @testset "Composite canopy scattering" begin
        μ, w = CanopyOptics.gauleg(5, 0.0, 1.0)
        LD = CanopyOptics.planophile_leaves2()
        diffuse = CanopyOptics.BiLambertianCanopyScattering(R = 0.4, T = 0.2)
        specular = CanopyOptics.SpecularCanopyScattering(nᵣ = 1.5, κ = 0.2)
        quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 32, n_azimuth = 12)
        composite = diffuse + specular

        @test composite isa CanopyOptics.CompositeCanopyScattering
        @test composite.components == (diffuse, specular)
        @test (diffuse + (specular + diffuse)).components == (diffuse, specular, diffuse)

        Zpp, Zmp = CanopyOptics.compute_Z_matrices(composite, μ, LD, 0; quadrature)
        Zpp_d, Zmp_d = CanopyOptics.compute_Z_matrices(diffuse, μ, LD, 0; quadrature)
        Zpp_s, Zmp_s = CanopyOptics.compute_Z_matrices(specular, μ, LD, 0; quadrature)
        @test Zpp ≈ Zpp_d .+ Zpp_s
        @test Zmp ≈ Zmp_d .+ Zmp_s

        Zpp_a, Zmp_a = CanopyOptics.compute_Z_matrices_aniso(composite, μ, LD, 2; quadrature)
        Zpp_ad, Zmp_ad = CanopyOptics.compute_Z_matrices_aniso(diffuse, μ, LD, 2; quadrature)
        Zpp_as, Zmp_as = CanopyOptics.compute_Z_matrices_aniso(specular, μ, LD, 2; quadrature)
        @test Zpp_a ≈ Zpp_ad .+ Zpp_as
        @test Zmp_a ≈ Zmp_ad .+ Zmp_as

        Zpp_stack, Zmp_stack = CanopyOptics.compute_Z_matrices_aniso_analytic(
            composite, μ, LD, 3; quadrature)
        @test Zpp_stack[:, :, 3] ≈ Zpp_a
        @test Zmp_stack[:, :, 3] ≈ Zmp_a

        Zpp_public_stack, Zmp_public_stack = CanopyOptics.compute_Z_matrices(
            composite, μ, LD, 0:3; quadrature)
        @test Zpp_public_stack == Zpp_stack
        @test Zmp_public_stack == Zmp_stack
    end

    @testset "Canopy Stokes expansion" begin
        μ = [0.35, 0.7]
        LD = CanopyOptics.spherical_leaves()
        quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 24, n_azimuth = 12)
        diffuse = CanopyOptics.BiLambertianCanopyScattering(R = 0.4, T = 0.2)
        specular = CanopyOptics.SpecularCanopyScattering(nᵣ = 1.5, κ = 0.2)

        Zpp_I, Zmp_I = CanopyOptics.compute_Z_matrices(
            diffuse, μ, LD, 0:1; quadrature)
        Zpp_4, Zmp_4 = CanopyOptics.compute_Z_matrices(
            diffuse, μ, LD, 0:1; quadrature, npol = 4)

        @test size(Zpp_4) == (4 * length(μ), 4 * length(μ), 2)
        @test Zpp_4[1:4:end, 1:4:end, :] == Zpp_I
        @test Zmp_4[1:4:end, 1:4:end, :] == Zmp_I
        for si in 1:4, sj in 1:4
            (si, sj) == (1, 1) && continue
            @test all(iszero, Zpp_4[si:4:end, sj:4:end, :])
            @test all(iszero, Zmp_4[si:4:end, sj:4:end, :])
        end

        Ωin = CanopyOptics.DirectionCosine(0.7, 0.25)
        Ωout = CanopyOptics.DirectionCosine(-0.4, 1.35)
        M = CanopyOptics.compute_reflection_mueller(specular, Ωin, Ωout, LD, 4)
        M_rev = CanopyOptics.compute_reflection_mueller(specular, Ωout, Ωin, LD, 4)
        P_hov = Diagonal([1.0, 1.0, -1.0, 1.0])
        @test M[1, 1] ≈ CanopyOptics.compute_reflection(specular, Ωin, Ωout, LD)
        @test abs(M[2, 1]) > 1e-12
        @test abs(M[3, 1]) > 1e-12
        @test isapprox(M_rev, P_hov * transpose(M) * P_hov; rtol = 1e-12, atol = 1e-14)

        Zpp_s1, Zmp_s1 = CanopyOptics.compute_Z_matrices(
            specular, μ, LD, 0; quadrature)
        Zpp_s4, Zmp_s4 = CanopyOptics.compute_Z_matrices(
            specular, μ, LD, 0; quadrature, npol = 4)
        Zpp_sstack, Zmp_sstack = CanopyOptics.compute_Z_matrices_aniso_analytic(
            specular, μ, LD, 1; quadrature)
        Zpp_s4_m, Zmp_s4_m = CanopyOptics.compute_Z_matrices_aniso_analytic(
            specular, μ, LD, 2; quadrature, npol = 4)
        @test Zpp_sstack[:, :, 1] ≈ Zpp_s1
        @test Zmp_sstack[:, :, 1] ≈ Zmp_s1
        @test Zpp_s4[1:4:end, 1:4:end] ≈ Zpp_s1
        @test Zmp_s4[1:4:end, 1:4:end] ≈ Zmp_s1
        @test any(abs.(Zpp_s4[2:4:end, 1:4:end]) .> 1e-12) ||
              any(abs.(Zmp_s4[2:4:end, 1:4:end]) .> 1e-12)
        # Nonzero m >= 1 Stokes U couplings from meridian-plane rotation
        @test any(abs.(Zmp_s4_m[3:4:end, 1:4:end, 2:3]) .> 1e-12)

        # Azimuthal symmetry at vertical nadir/zenith viewing (μ = 1, m = 0): Q, U vanish
        μ_vert = [0.45, 1.0]
        LD_plano = CanopyOptics.planophile_leaves2()
        quad_fine = CanopyOptics.CanopyQuadrature(n_leaf = 24, n_azimuth = 32)
        _, Zmp_vert = CanopyOptics.compute_Z_matrices(
            specular, μ_vert, LD_plano, 0; quadrature = quad_fine, npol = 4)
        v_blk = 5:8
        @test abs(Zmp_vert[v_blk[2], 1]) <= 1e-13
        @test abs(Zmp_vert[v_blk[3], 1]) <= 1e-13
        @test abs(Zmp_vert[v_blk[2], v_blk[1]]) <= 1e-13
        @test abs(Zmp_vert[v_blk[2], v_blk[2]]) <= 1e-13

        composite = diffuse + specular
        Zpp_c4, Zmp_c4 = CanopyOptics.compute_Z_matrices(
            composite, μ, LD, 0; quadrature, npol = 4)
        Zpp_d4, Zmp_d4 = CanopyOptics.compute_Z_matrices(
            diffuse, μ, LD, 0; quadrature, npol = 4)
        @test Zpp_c4 ≈ Zpp_d4 .+ Zpp_s4
        @test Zmp_c4 ≈ Zmp_d4 .+ Zmp_s4
    end

    @testset "Wood reflectance and Lambertian wood scattering" begin
        μ, _ = CanopyOptics.gauleg(5, 0.0, 1.0)
        LD = CanopyOptics.spherical_leaves()
        quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 24)

        constant = CanopyOptics.ConstantWoodReflectance(R = 0.23)
        @test CanopyOptics.wood_reflectance(constant) == 0.23
        @test CanopyOptics.wood_reflectance(constant, [450.0, 550.0]) == [0.23, 0.23]

        lut = CanopyOptics.LUTWoodReflectance([400.0, 500.0, 600.0],
                                             [0.10, 0.20, 0.40])
        @test CanopyOptics.wood_reflectance(lut, 450.0) ≈ 0.15
        @test CanopyOptics.wood_reflectance(lut, 1e7 / 500.0; grid_unit = :cm_inv) ≈ 0.20
        @test CanopyOptics.wood_reflectance(lut, 350.0) ≈ 0.10

        poly = CanopyOptics.PolynomialWoodReflectance(
            coeffs = [0.20, 0.05], x_offset = 400.0, x_scale = 100.0)
        @test CanopyOptics.wood_reflectance(poly, 500.0) ≈ 0.25

        poly_sum(c) = begin
            p = CanopyOptics.PolynomialWoodReflectance(
                coeffs = c, x_offset = 400.0, x_scale = 100.0)
            sum(CanopyOptics.wood_reflectance(p, [400.0, 500.0, 600.0]))
        end
        @test all(isfinite, ForwardDiff.gradient(poly_sum, [0.2, 0.05, 0.01]))

        wood = CanopyOptics.LambertianWoodCanopyScattering(constant)
        diffuse_ref = CanopyOptics.BiLambertianCanopyScattering(R = 0.23, T = 0.0)
        Zpp_w, Zmp_w = CanopyOptics.compute_Z_matrices(
            wood, μ, LD, 0:2; quadrature)
        Zpp_d, Zmp_d = CanopyOptics.compute_Z_matrices(
            diffuse_ref, μ, LD, 0:2; quadrature)
        @test Zpp_w == Zpp_d
        @test Zmp_w == Zmp_d

        spectral_wood = CanopyOptics.LambertianWoodCanopyScattering(reflectance = lut)
        @test_throws ArgumentError CanopyOptics.compute_Z_matrices(
            spectral_wood, μ, LD, 0; quadrature)
        Zpp_lut, Zmp_lut = CanopyOptics.compute_Z_matrices(
            spectral_wood, μ, LD, 0; quadrature, spectral_coordinate = 500.0)
        Zpp_ref, Zmp_ref = CanopyOptics.compute_Z_matrices(
            CanopyOptics.BiLambertianCanopyScattering(R = 0.20, T = 0.0),
            μ, LD, 0; quadrature)
        @test Zpp_lut == Zpp_ref
        @test Zmp_lut == Zmp_ref
    end

    @testset "Mixed canopy components" begin
        μ, _ = CanopyOptics.gauleg(4, 0.0, 1.0)
        μ = collect(μ)
        leaf_LD = CanopyOptics.spherical_leaves()
        wood_LD = CanopyOptics.erectophile_leaves()
        quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 24, n_azimuth = 8)

        leaf = CanopyOptics.BiLambertianCanopyScattering(R = 0.45, T = 0.05)
        wood = CanopyOptics.LambertianWoodCanopyScattering(R = 0.20)

        leaf_component = CanopyOptics.CanopyComponent(
            scatterer = leaf, LAD = leaf_LD, area_index = 2.0)
        single = CanopyOptics.MixedCanopy(leaf_component)
        Zpp_single, Zmp_single = CanopyOptics.compute_Z_matrices(
            single, μ, 0:2; quadrature, npol = 4)
        Zpp_direct, Zmp_direct = CanopyOptics.compute_Z_matrices(
            leaf, μ, leaf_LD, 0:2; quadrature, npol = 4)
        @test Zpp_single ≈ Zpp_direct
        @test Zmp_single ≈ Zmp_direct

        wood_component = CanopyOptics.CanopyComponent(
            scatterer = wood, LAD = wood_LD, AI = 1.0,
            clumping = CanopyOptics.ConstantClumping(Ω = 0.5))
        mixed = CanopyOptics.MixedCanopy(leaf_component, wood_component)

        G_leaf = vec(CanopyOptics.G(μ, leaf_LD; quadrature))
        G_wood = vec(CanopyOptics.G(μ, wood_LD; quadrature))
        @test CanopyOptics.bulk_G(mixed, μ; clumped = false, quadrature) ≈
              2.0 .* G_leaf .+ G_wood
        @test CanopyOptics.bulk_G(mixed, μ; clumped = true, quadrature) ≈
              2.0 .* G_leaf .+ 0.5 .* G_wood

        # Interception × albedo × Z of the mixture equals the light scattered by its parts,
        # taken from kernels from which no albedo is divided out.
        scattered(R, T, LD, area) = begin
            faces = CanopyOptics.DorsiventralBiLambertianCanopyScattering(R, T, R, T)
            Z = CanopyOptics.compute_Z_matrices_directional(faces, μ, LD, 0; quadrature)
            intercepted = area .* CanopyOptics.G(μ, LD; quadrature)'
            (intercepted .* Z.Zpp[:, :, 1], intercepted .* Z.Zmp[:, :, 1])
        end
        # The wood, of area 1, counts with Ω = 0.5 by default.
        for (options, wood_area) in (((;), 0.5), ((; clumped = false), 1.0))
            Zpp, Zmp = CanopyOptics.compute_Z_matrices(mixed, μ, 0; quadrature, options...)
            light = (CanopyOptics.bulk_G(mixed, μ; quadrature, options...) .*
                     CanopyOptics.bulk_albedo(mixed, μ; quadrature, options...))'
            parts = scattered(0.45, 0.05, leaf_LD, 2.0) .+ scattered(0.20, 0.0, wood_LD, wood_area)
            @test light .* Zpp ≈ parts[1]
            @test light .* Zmp ≈ parts[2]
        end
    end

    @testset "TreeCanopy convenience constructors" begin
        # All convenience constructors are exported.
        @test isdefined(CanopyOptics, :LeafComponent)
        @test isdefined(CanopyOptics, :StemComponent)
        @test isdefined(CanopyOptics, :BranchComponent)
        @test isdefined(CanopyOptics, :TreeCanopy)

        # ---- LeafComponent defaults ----
        leaf = CanopyOptics.LeafComponent(LAI = 3.5)
        @test leaf isa CanopyOptics.CanopyComponent
        @test leaf.area_index == 3.5
        @test leaf.scatterer isa CanopyOptics.BiLambertianCanopyScattering
        # Default angle distribution is spherical: G(μ) = 0.5 (constant
        # Ross-Nilson G; the extinction coefficient K_b = G/μ is what
        # depends on μ).
        μ_test = [0.25, 0.5, 0.75, 1.0]
        @test all(isapprox.(vec(CanopyOptics.G(μ_test, leaf.LAD)), 0.5; rtol = 1e-2))

        # ---- StemComponent defaults ----
        stem = CanopyOptics.StemComponent(SAI = 0.9)
        @test stem.area_index == 0.9
        @test stem.scatterer isa CanopyOptics.LambertianWoodCanopyScattering
        @test CanopyOptics.wood_reflectance(stem.scatterer) == 0.25
        # Erectophile leaves: G(μ) increases as μ → 0 (more interception
        # at low sun angles), and is small at μ = 1 (little interception
        # at overhead sun) — opposite shape to planophile / horizontal.
        G_stem = vec(CanopyOptics.G(μ_test, stem.LAD))
        @test G_stem[1] > G_stem[end]
        @test all(0.0 .< G_stem .< 1.0)

        # ---- BranchComponent defaults ----
        branch = CanopyOptics.BranchComponent(BAI = 0.1)
        @test branch.area_index == 0.1
        @test branch.scatterer isa CanopyOptics.LambertianWoodCanopyScattering
        @test CanopyOptics.wood_reflectance(branch.scatterer) == 0.30
        # Plagiophile (~45° tilted) sits BETWEEN spherical and
        # erectophile in the μ → 0 limit (G at low sun is moderate, not
        # extreme).
        G_branch = vec(CanopyOptics.G(μ_test, branch.LAD))
        @test all(0.0 .< G_branch .< 1.0)

        # ---- Scalar vs AbstractWoodReflectance R ----
        stem_lut = CanopyOptics.StemComponent(
            SAI = 0.9,
            R = CanopyOptics.LUTWoodReflectance(
                grid = [400.0, 800.0, 2500.0],
                R = [0.10, 0.20, 0.45],
                grid_unit = :nm,
            ),
        )
        @test stem_lut.scatterer isa CanopyOptics.LambertianWoodCanopyScattering
        @test CanopyOptics.wood_reflectance(stem_lut.scatterer, 800.0) ≈ 0.20
        @test CanopyOptics.wood_reflectance(stem_lut.scatterer, 400.0) ≈ 0.10

        # ---- TreeCanopy: leaf-only when SAI = BAI = 0 ----
        canopy_leaves = CanopyOptics.TreeCanopy(LAI = 4.0)
        @test canopy_leaves isa CanopyOptics.MixedCanopy
        @test length(canopy_leaves.components) == 1
        # bulk_G must match the analytical leaf-only AI · G(μ).
        leaf_LD = CanopyOptics.spherical_leaves()
        G_leaf  = vec(CanopyOptics.G(μ_test, leaf_LD))
        @test CanopyOptics.bulk_G(canopy_leaves, μ_test) ≈ 4.0 .* G_leaf

        # ---- TreeCanopy: full 3-component ----
        canopy_full = CanopyOptics.TreeCanopy(LAI = 4.0, SAI = 0.9, BAI = 0.1)
        @test length(canopy_full.components) == 3
        # AI accounting: areas in each component match the constructor inputs.
        @test canopy_full.components[1].area_index == 4.0
        @test canopy_full.components[2].area_index == 0.9
        @test canopy_full.components[3].area_index == 0.1
        # bulk_G must equal Σ_c AI_c · G_c — directly verifiable.
        G_full_expected = 4.0 .* G_leaf .+
                          0.9 .* vec(CanopyOptics.G(μ_test, stem.LAD)) .+
                          0.1 .* vec(CanopyOptics.G(μ_test, branch.LAD))
        @test CanopyOptics.bulk_G(canopy_full, μ_test) ≈ G_full_expected

        # ---- TreeCanopy: SAI > 0, BAI = 0 (two-component) ----
        canopy_stem = CanopyOptics.TreeCanopy(LAI = 4.0, SAI = 0.9)
        @test length(canopy_stem.components) == 2
        @test canopy_stem.components[2].area_index == 0.9

        # ---- compute_Z_matrices: TreeCanopy plugs into the standard path ----
        μ_z, _ = CanopyOptics.gauleg(4, 0.0, 1.0)
        μ_z = collect(μ_z)
        quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 24, n_azimuth = 8)
        Zpp, Zmp = CanopyOptics.compute_Z_matrices(canopy_full, μ_z, 0;
                                                   quadrature = quadrature)
        @test all(isfinite, Zpp)
        @test all(isfinite, Zmp)

        # ---- Bark spectrum: Z at one wavelength equals Z with that constant bark ----
        bark_lut = CanopyOptics.TreeCanopy(LAI = 4.0, SAI = 0.9, stem_kwargs = (; R =
            CanopyOptics.LUTWoodReflectance(grid = [400.0, 800.0, 2500.0], R = [0.10, 0.20, 0.45])))
        bark_800 = CanopyOptics.TreeCanopy(LAI = 4.0, SAI = 0.9, stem_kwargs = (; R = 0.20))
        for m in (0, 0:2)
            @test all(CanopyOptics.compute_Z_matrices(bark_lut, μ_z, m; quadrature,
                                                      spectral_coordinate = 800.0) .≈
                      CanopyOptics.compute_Z_matrices(bark_800, μ_z, m; quadrature))
        end

        # ---- Float32 path with explicit scatterer / LAD ----
        leaf32 = CanopyOptics.LeafComponent(
            LAI = Float32(3.5),
            scatterer = CanopyOptics.BiLambertianCanopyScattering{Float32}(),
            LAD = CanopyOptics.spherical_leaves(Float32),
        )
        @test typeof(leaf32.scatterer.R) === Float32
        @test typeof(leaf32.area_index) === Float32
        @test leaf32.clumping isa CanopyOptics.NoClumping{Float32}

        # ---- Float32 path with ALL DEFAULTS ----
        # Reviewer Finding #1: the convenience defaults must pick up
        # FT from the area-index argument, not silently promote to
        # Float64 via Float64 default literals (R = 0.25, etc.).
        leaf_default32 = CanopyOptics.LeafComponent(LAI = Float32(4))
        @test typeof(leaf_default32.area_index) === Float32
        @test typeof(leaf_default32.scatterer.R) === Float32
        @test typeof(leaf_default32.scatterer.T) === Float32
        @test leaf_default32.clumping isa CanopyOptics.NoClumping{Float32}

        stem_default32 = CanopyOptics.StemComponent(SAI = Float32(0.9))
        @test typeof(stem_default32.area_index) === Float32
        @test typeof(CanopyOptics.wood_reflectance(stem_default32.scatterer)) === Float32
        @test stem_default32.clumping isa CanopyOptics.NoClumping{Float32}

        branch_default32 = CanopyOptics.BranchComponent(BAI = Float32(0.1))
        @test typeof(branch_default32.area_index) === Float32
        @test typeof(CanopyOptics.wood_reflectance(branch_default32.scatterer)) === Float32

        # TreeCanopy at Float32 must produce Float32 components for
        # every population.
        tree32 = CanopyOptics.TreeCanopy(LAI = Float32(4),
                                          SAI = Float32(0.9),
                                          BAI = Float32(0.1))
        for c in tree32.components
            @test typeof(c.area_index) === Float32
            @test c.clumping isa CanopyOptics.NoClumping{Float32}
        end

        # ---- Negative-area validation (Finding #3) ----
        @test_throws DomainError CanopyOptics.LeafComponent(LAI = -1.0)
        @test_throws DomainError CanopyOptics.StemComponent(SAI = -0.1)
        @test_throws DomainError CanopyOptics.BranchComponent(BAI = -0.05)
        @test_throws DomainError CanopyOptics.TreeCanopy(LAI = -1.0)
        @test_throws DomainError CanopyOptics.TreeCanopy(LAI = 4.0, SAI = -0.1)
        @test_throws DomainError CanopyOptics.TreeCanopy(LAI = 4.0, BAI = -0.05)
        # Zero is allowed (LAI = 0 for a bare canopy, SAI / BAI = 0 to
        # omit those populations).
        bare = CanopyOptics.TreeCanopy(LAI = 0.0)
        @test all(iszero, CanopyOptics.bulk_albedo(bare, μ_z))
        @test length(CanopyOptics.TreeCanopy(LAI = 4.0, SAI = 0.0).components) == 1
    end

    @testset "Canopy Z supports ForwardDiff parameters" begin
        μ, _ = CanopyOptics.gauleg(4, 0.0, 1.0)
        LD = CanopyOptics.spherical_leaves()

        diffuse_sum(x) = begin
            mod = CanopyOptics.BiLambertianCanopyScattering(R = x[1], T = x[2])
            Z⁺⁺, Z⁻⁺ = CanopyOptics.compute_Z_matrices(
                mod, μ, LD, 0:2; quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 12))
            sum(Z⁺⁺) + sum(Z⁻⁺)
        end
        diffuse_grad = ForwardDiff.gradient(diffuse_sum, [0.4, 0.2])
        @test all(isfinite, diffuse_grad)

        specular_sum(x) = begin
            mod = CanopyOptics.SpecularCanopyScattering(nᵣ = x[1], κ = x[2])
            Z⁺⁺, Z⁻⁺ = CanopyOptics.compute_Z_matrices(
                mod, μ, LD, 0:1; quadrature = CanopyOptics.CanopyQuadrature(n_azimuth = 8))
            sum(Z⁺⁺) + sum(Z⁻⁺)
        end
        specular_grad = ForwardDiff.gradient(specular_sum, [1.5, 0.2])
        @test all(isfinite, specular_grad)

        # Bark reflectance changes both the mixed Z and its factor; their product is linear in it.
        scattered(R) = begin
            canopy = CanopyOptics.MixedCanopy(
                CanopyOptics.LeafComponent(LAI = 2.0),
                CanopyOptics.CanopyComponent(CanopyOptics.LambertianWoodCanopyScattering(R = R),
                                             CanopyOptics.erectophile_leaves(), 1.0))
            sum(sum(CanopyOptics.compute_Z_matrices(canopy, μ, 0)) .*
                CanopyOptics.bulk_albedo(canopy, μ)')
        end
        @test ForwardDiff.derivative(scattered, 0.3) ≈ (scattered(0.5) - scattered(0.1)) / 0.4
    end

    @testset "dielectric sanity" begin
        w = CanopyOptics.LiquidPureWater()
        ϵ_w = CanopyOptics.dielectric(w, 283.0, 10.0)
        @test real(ϵ_w) > 0
        @test imag(ϵ_w) > 0

        # Sea water conductivity R_T/R_15 - 1 = α₀(S)(T - 15)/(α₁(S) + T) (Meissner & Wentz
        # 2004, Eq. 14), so (T - 15)/(R_T/R_15 - 1) is linear in T. The ionic part of ε
        # is what remains at low frequency; sea water of salinity 35 is the reference.
        ionic(S, T) = imag(CanopyOptics.dielectric(
            CanopyOptics.LiquidSaltWater(S = S), 273.15 + T, 1e-7))
        ratio(S, T) = ionic(S, T) / ionic(35.0, T)
        line(T) = (T - 15) / (ratio(5.0, T) / ratio(5.0, 15.0) - 1)
        @test (line(25.0) - line(5.0)) / 20 ≈ (line(35.0) - line(25.0)) / 10 rtol = 1e-2

        # Standard sea water conducts 42.914 mS/cm at salinity 35 and 15 °C (UNESCO 1983);
        # the ionic part of ε'' is σ/(2π ε₀ f).
        ε₀ = 8.8541878128e-12 # F/m
        @test ionic(35.0, 15.0) * 2π * ε₀ * 1e-7 * 1e9 ≈ 4.2914 rtol = 1e-4

        ice = CanopyOptics.PureIce()
        ϵ_i = CanopyOptics.dielectric(ice, 253.0, 10.0)
        @test real(ϵ_i) > 0
        @test imag(ϵ_i) > 0
        @test imag(ϵ_i) < imag(ϵ_w)

        # Vegetation: Ulaby & El-Rayes 1987 leaf model.
        # Dry leaf (M_g=0) collapses to the non-dispersive residual ε_r(0)=1.7.
        ε_dry = dielectric(LeafUlabyElRayes1987(M_g = 0.0), 295.0, 5.0)
        @test ε_dry ≈ 1.7 + 0im

        # Mid-moisture, C-band: real part should sit in the documented
        # 10–30 range for fresh leaves (Ulaby & Long 2014, Fig. 11-12).
        ε_mid = dielectric(LeafUlabyElRayes1987(M_g = 0.5), 295.0, 5.0)
        @test 10 ≤ real(ε_mid) ≤ 30
        @test imag(ε_mid) > 0          # loss positive (physics convention)
        @test real(ε_mid) > real(ε_dry)

        # Real part rises monotonically with moisture at fixed frequency.
        ε_lo = dielectric(LeafUlabyElRayes1987(M_g = 0.2), 295.0, 5.0)
        ε_hi = dielectric(LeafUlabyElRayes1987(M_g = 0.6), 295.0, 5.0)
        @test real(ε_lo) < real(ε_mid) < real(ε_hi)

        # Closed-form moisture-free limit: at M_g = 0 the volume fractions
        # vanish (v_fw = v_b = 0), so ε reduces to the residual term
        # ε_r(0) = 1.7 at any frequency (Eq. 11 with M_g = 0). Pure-formula
        # check; not a regression, so any future drift in the residual
        # coefficients trips it.
        for f in (0.5, 5.0, 20.0)
            ε_dryf = dielectric(LeafUlabyElRayes1987(M_g = 0.0), 295.0, f)
            @test ε_dryf ≈ 1.7 + 0im
        end

        # Pinned regression values — locks current implementation against
        # accidental sign flips or coefficient drift. Cross-validate against
        # an independent reference (e.g. MWMOD, Mätzler review code) before
        # treating these as ground truth.
        @test dielectric(LeafUlabyElRayes1987(M_g = 0.5), 295.0,  1.0) ≈
              18.039 + 6.471im rtol=1e-3
        @test dielectric(LeafUlabyElRayes1987(M_g = 0.5), 295.0, 10.0) ≈
              12.339 + 5.157im rtol=1e-3

        # Float32 stability: same input precision in, same out.
        ε32 = dielectric(LeafUlabyElRayes1987{Float32}(0.5f0, 1.27f0), 295f0, 5f0)
        @test ε32 isa Complex{Float32}

        # ForwardDiff-friendly through M_g and σ.
        ∂Mg = ForwardDiff.derivative(
            M -> real(dielectric(LeafUlabyElRayes1987(M_g = M), 295.0, 5.0)), 0.5)
        @test isfinite(∂Mg) && ∂Mg > 0
        ∂σ  = ForwardDiff.derivative(
            σ -> imag(dielectric(LeafUlabyElRayes1987(M_g = 0.5, σ = σ), 295.0, 1.0)), 1.27)
        @test isfinite(∂σ) && ∂σ > 0

        # Out-of-range moisture and out-of-domain frequency both trip the
        # bounds check (model is documented for 0.2–20 GHz).
        @test_throws ArgumentError dielectric(LeafUlabyElRayes1987(M_g = 0.8),  295.0,   5.0)
        @test_throws ArgumentError dielectric(LeafUlabyElRayes1987(M_g = 0.5),  295.0,  -1.0)
        @test_throws ArgumentError dielectric(LeafUlabyElRayes1987(M_g = 0.5),  295.0,   0.1)
        @test_throws ArgumentError dielectric(LeafUlabyElRayes1987(M_g = 0.5),  295.0, 100.0)
    end

    @testset "Analytic BiLambertian canopy Fourier moments" begin
        grid = collect(range(0.0, 1.0, length = 50))

        @testset "one-sided leaf projection moments" begin
            for μ in grid, μ_L in grid
                P, N = CanopyOptics._one_sided_projection_moments(μ, μ_L, 32)

                # P₀ is Shultis-Myneni's H function.
                @test isapprox(P[1], CanopyOptics.H(μ, μ_L); rtol = 1e-14, atol = 1e-14)

                a = μ * μ_L
                b = sqrt(max(0.0, 1 - μ^2)) * sqrt(max(0.0, 1 - μ_L^2))
                for m in 0:32
                    target = m == 0 ? a : (m == 1 ? b / 2 : 0.0)
                    @test isapprox(P[m + 1] - N[m + 1], target; rtol = 1e-14, atol = 1e-14)
                end
            end
        end

        μ, w = CanopyOptics.gauleg(8, 0.0, 1.0)
        LADs = (
            CanopyOptics.spherical_leaves(),
            CanopyOptics.planophile_leaves2(),
            CanopyOptics.erectophile_leaves(),
        )
        RTs = ((0.45, 0.05), (0.5, 0.5))

        @testset "m=0 matches Shultis-Myneni Eq. 45 assembly" begin
            for LD in LADs, (R, T) in RTs
                mod = CanopyOptics.BiLambertianCanopyScattering(R = R, T = T)
                quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 64)
                Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                    mod, μ, LD, 0; quadrature)
                Zpp_ref, Zmp_ref = CanopyOptics.compute_Z_matrices(
                    mod, μ, LD, 0; quadrature)

                @test _relerr(Zpp[:, :, 1], Zpp_ref) ≤ 1e-12
                @test _relerr(Zmp[:, :, 1], Zmp_ref) ≤ 1e-12
            end
        end

        @testset "analytic path preserves ForwardDiff derivatives" begin
            LD = CanopyOptics.spherical_leaves()
            quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 24)

            function zsum_μ(x)
                mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.45, T = 0.05)
                Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                    mod, x, LD, 2; quadrature)
                return sum(Zpp) + sum(Zmp)
            end
            ∂μ = ForwardDiff.gradient(zsum_μ, [0.3, 0.7])
            @test all(isfinite, ∂μ)
            @test any(abs.(∂μ) .> 0)

            function zsum_leaf(ρτ)
                mod = CanopyOptics.BiLambertianCanopyScattering(R = ρτ[1], T = ρτ[2])
                Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                    mod, μ, LD, 2; quadrature)
                return sum(Zpp) + sum(Zmp)
            end
            ∂leaf = ForwardDiff.gradient(zsum_leaf, [0.45, 0.05])
            @test all(isfinite, ∂leaf)
        end

        @testset "legacy aniso signatures delegate to analytic closure" begin
            μb, _ = CanopyOptics.gauleg(4, 0.0, 1.0)
            for LD in LADs, (R, T) in RTs
                mod = CanopyOptics.BiLambertianCanopyScattering(R = R, T = T)
                quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 64)
                Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                    mod, μb, LD, 4; quadrature)
                Zpp_public, Zmp_public = CanopyOptics.compute_Z_matrices(
                    mod, μb, LD, 0:4; quadrature)
                @test Zpp_public == Zpp
                @test Zmp_public == Zmp

                for m in 0:4
                    Zpp_single, Zmp_single = CanopyOptics.compute_Z_matrices(
                        mod, μb, LD, m; quadrature)
                    Zpp_aniso, Zmp_aniso = CanopyOptics.compute_Z_matrices_aniso(
                        mod, μb, LD, m; quadrature)
                    Zpp_compat, Zmp_compat = CanopyOptics.compute_Z_matrices_aniso(
                        mod, μb, LD, nothing, nothing, m; quadrature)

                    @test Zpp[:, :, m + 1] == Zpp_single == Zpp_aniso == Zpp_compat
                    @test Zmp[:, :, m + 1] == Zmp_single == Zmp_aniso == Zmp_compat
                end
            end
        end

        @testset "vSmartMOM normalization and reciprocity" begin
            mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.5, T = 0.5)
            LD = CanopyOptics.spherical_leaves()
            quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 64)
            Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                mod, μ, LD, 32; quadrature)

            flux = vec(sum(w .* (Zpp[:, :, 1] .+ Zmp[:, :, 1]), dims = 1))
            @test all(abs.(flux .- 2) .≤ 2e-3)

            for LD in LADs
                mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.45, T = 0.05)
                Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                    mod, μ, LD, 32; quadrature)
                G = vec(CanopyOptics.G(Array(μ), LD))

                for m in 0:32
                    Wpp = Zpp[:, :, m + 1] .* reshape(G, 1, :)
                    Wmp = Zmp[:, :, m + 1] .* reshape(G, 1, :)
                    @test _relerr(Wpp, transpose(Wpp)) ≤ 1e-12
                    @test _relerr(Wmp, transpose(Wmp)) ≤ 1e-12
                end
            end
        end

        @testset "high-order smoke" begin
            mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.45, T = 0.05)
            Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                mod, μ, CanopyOptics.spherical_leaves(), 64;
                quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 48))

            @test all(isfinite, Zpp)
            @test all(isfinite, Zmp)
            @test maximum(abs.(Zpp)) < 10
            @test maximum(abs.(Zmp)) < 10
            @test all(diag(Zpp[:, :, 1]) .≥ 0)
            @test all(diag(Zmp[:, :, 1]) .≥ 0)
        end

        @testset "fully absorbing leaf limit" begin
            mod = CanopyOptics.BiLambertianCanopyScattering(R = 0.0, T = 0.0)
            Zpp, Zmp = CanopyOptics.compute_Z_matrices_aniso_analytic(
                mod, μ, CanopyOptics.spherical_leaves(), 4;
                quadrature = CanopyOptics.CanopyQuadrature(n_leaf = 16))

            @test all(iszero, Zpp)
            @test all(iszero, Zmp)
        end
    end
end
