# PROSPECT-PRO leaf from 300 to 2500 nm behind two flavonoid-bearing epidermal skins.

@testset "ScreenedLeaf" begin
    idx(λ) = λ - 300 + 1
    rev(λ) = 2501 - λ

    @testset "Energy closes and invalid inputs are refused" begin
        for FT in (Float32, Float64)
            tol = 12 * eps(FT)
            edges = wavelength_to_wavenumber(FT(300):one(FT):FT(2500))
            for flav in (zero(FT), FT(27))
                leaf = @inferred ScreenedLeaf(LeafProspectProProperties{FT}(); flavonoids = flav)
                b = @inferred screened_budget(leaf)
                @test all(v -> eltype(v) === FT && length(v) == 2201, values(b))
                @test all(v -> all(x -> isfinite(x) && zero(FT) <= x <= one(FT), v), values(b))
                @test all(b.inside .+ b.skin .== b.absorptance)
                @test maximum(
                    abs.(b.reflectance .+ b.transmission .+ b.inside .+ b.skin .- one(FT)),
                ) <= tol
                @test all(iszero, b.skin[idx(450):end])
                iszero(flav) && @test all(iszero, b.skin)

                r, t = @inferred leaf_spectrum(leaf, edges)
                sh = @inferred leaf_pigment_shares(leaf, edges)
                @test eltype(r) === FT && eltype(t) === FT
                @test eltype(sh.chlorophyll) === FT && eltype(sh.carotenoids) === FT
                @test all(zero(FT) .<= sh.chlorophyll .+ sh.carotenoids .<= one(FT) + tol)

                comp = @inferred CompositeLeaf(leaf, ConstantLeaf(FT(0.03), zero(FT)))
                rc, tc = @inferred leaf_spectrum(comp, FT[1000, 4000, 33000, 40000])
                @test eltype(rc) === FT && rc[1] == FT(0.03) && rc[3] == FT(0.03)
                @test zero(FT) <= rc[2] + tc[2] <= one(FT)
            end
        end

        pro = LeafProspectProProperties()
        @test_throws UndefKeywordError ScreenedLeaf(pro)
        for bad in (-1.0, NaN, Inf, true)
            @test_throws ArgumentError ScreenedLeaf(pro; flavonoids = bad)
        end
        @test ScreenedLeaf(pro; flavonoids = 0.0) == ScreenedLeaf(pro; flavonoids = -0.0)
        @test hash(ScreenedLeaf(pro; flavonoids = 0.0)) ==
              hash(ScreenedLeaf(pro; flavonoids = -0.0))
        @test CanopyOptics.spectral_domain(ScreenedLeaf(pro; flavonoids = 0.0)) ==
              (1.0e7 / 2500.5, 1.0e7 / 299.5)
    end

    @testset "Beyond 450 nm it is the PROSPECT leaf to rounding" begin
        for FT in (Float32, Float64)
            tol = 12 * eps(FT)
            opt_pro = LeafOpticalProperties{FT}()
            edges_450 = wavelength_to_wavenumber(FT(450):one(FT):FT(2500))
            for inner in (
                LeafProspectProProperties{FT}(),
                LeafProspectProProperties{FT}(Cm = FT(0.010)),
            ),
                flav in (zero(FT), FT(27))

                screened = ScreenedLeaf(inner; flavonoids = flav)
                b_s = screened_budget(screened)
                b_p = prospect_budget(inner, opt_pro)
                @test maximum(abs.(b_s.reflectance[idx(450):end] .- b_p.reflectance[51:end])) <= tol
                @test maximum(
                    abs.(b_s.transmission[idx(450):end] .- b_p.transmission[51:end]),
                ) <= tol
                @test maximum(
                    abs.(b_s.absorptance[idx(450):end] .- b_p.absorptance[51:end]),
                ) <= tol
                @test maximum(abs.(b_s.inside[idx(450):end] .- b_p.absorptance[51:end])) <= tol

                r_s, t_s = leaf_spectrum(screened, edges_450)
                r_p, t_p = leaf_spectrum(inner, edges_450)
                @test maximum(abs.(r_s .- r_p)) <= tol
                @test maximum(abs.(t_s .- t_p)) <= tol

                sh_s = leaf_pigment_shares(screened, edges_450)
                sh_p = leaf_pigment_shares(inner, edges_450)
                @test maximum(abs.(sh_s.chlorophyll .- sh_p.chlorophyll)) <= tol
                @test maximum(abs.(sh_s.carotenoids .- sh_p.carotenoids)) <= tol
            end
        end
    end

    @testset "No step above 2 % at 400 nm or above 1 % in pigment shares at 450 nm" begin
        table = CanopyOptics.screened_optics(Float64)
        for k in (table.optics.Kcab, table.optics.Kcar)
            extrap = 2 * k[idx(399)] - k[idx(398)]
            @test abs(k[idx(400)] - extrap) / k[idx(400)] < 0.02
        end
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        for inner in (LeafProspectProProperties(), LeafProspectProProperties(Cm = 0.010)),
            flav in (0.0, 27.0)

            sh = leaf_pigment_shares(ScreenedLeaf(inner; flavonoids = flav), edges)
            for v in (sh.chlorophyll, sh.carotenoids)
                extrap = 2 * v[rev(450)] - v[rev(451)]
                @test abs(v[rev(449)] - extrap) < 0.01
            end
        end
    end

    @testset "More flavonoids lower pigment shares at 365 nm and reflectance never rises" begin
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        inner = LeafProspectProProperties()
        r_prev, _ = leaf_spectrum(ScreenedLeaf(inner; flavonoids = 0.0), edges)
        sh_prev = leaf_pigment_shares(ScreenedLeaf(inner; flavonoids = 0.0), edges)
        for flav in (10.0, 27.0, 60.0)
            leaf = ScreenedLeaf(inner; flavonoids = flav)
            r, _ = leaf_spectrum(leaf, edges)
            sh = leaf_pigment_shares(leaf, edges)
            @test sh.chlorophyll[rev(365)] < sh_prev.chlorophyll[rev(365)]
            @test sh.carotenoids[rev(365)] < sh_prev.carotenoids[rev(365)]
            @test all(r .<= r_prev)
            r_prev, sh_prev = r, sh
        end
    end

    @testset "Excitation at 365 over 450 nm reproduces the trial" begin
        table = CanopyOptics.screened_optics(Float64)
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        trial_inner = LeafProspectProProperties(
            N = 1.5, Ccab = 40.0, Ccar = 10.0, Canth = 0.5, Cbrown = 0.0, Cm = 0.010,
        )
        flav_25 = -log(0.25) / table.flavonoids[idx(375)]
        @test exp(-table.flavonoids[idx(375)] * flav_25) ≈ 0.25

        function excitation(flav, λ)
            leaf = ScreenedLeaf(trial_inner; flavonoids = flav)
            b = screened_budget(leaf)
            sh = leaf_pigment_shares(leaf, edges)
            return b.absorptance[idx(λ)] * (sh.chlorophyll[rev(λ)] + 0.7 * sh.carotenoids[rev(λ)])
        end

        @test isapprox(excitation(0.0, 365) / excitation(0.0, 450), 1.05; atol = 0.02)
        @test isapprox(excitation(flav_25, 365) / excitation(flav_25, 450), 0.20; atol = 0.02)
    end

    @testset "ForwardDiff derivatives agree with finite differences" begin
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        uv_band = [25000.0; 33333.33;;]
        h = 1.0e-5

        f_flav_share(c) = leaf_pigment_shares(
            ScreenedLeaf(LeafProspectProProperties(); flavonoids = c), edges,
        ).chlorophyll[rev(365)]
        d_flav = ForwardDiff.derivative(f_flav_share, 25.0)
        @test isfinite(d_flav) && d_flav < 0
        @test isapprox(
            d_flav, (f_flav_share(25.0 + h) - f_flav_share(25.0 - h)) / (2 * h); rtol = 1e-6,
        )
        d_flav_zero = ForwardDiff.derivative(f_flav_share, 0.0)
        @test isfinite(d_flav_zero) && d_flav_zero < 0
        @test isapprox(
            d_flav_zero, (f_flav_share(h) - f_flav_share(0.0)) / h; rtol = 1e-4,
        )

        f_flav_band(c) = begin
            r, _ = leaf_spectrum(
                ScreenedLeaf(LeafProspectProProperties(); flavonoids = c), edges,
            )
            only(band_average(r, edges, uv_band, FlatWeight()))
        end
        d_band = ForwardDiff.derivative(f_flav_band, 10.0)
        @test isfinite(d_band) && d_band < 0
        @test isapprox(
            d_band, (f_flav_band(10.0 + h) - f_flav_band(10.0 - h)) / (2 * h); rtol = 1e-5,
        )

        f_cab(cab) = begin
            leaf = ScreenedLeaf(LeafProspectProProperties(Ccab = cab); flavonoids = 25.0)
            sh = leaf_pigment_shares(leaf, edges)
            b = screened_budget(leaf)
            b.absorptance[idx(365)] * sh.chlorophyll[rev(365)]
        end
        d_cab = ForwardDiff.derivative(f_cab, 40.0)
        @test isfinite(d_cab) && d_cab > 0
        @test isapprox(d_cab, (f_cab(40.0 + h) - f_cab(40.0 - h)) / (2 * h); rtol = 1e-5)
    end
end
