# PROSPECT-PRO leaf from 300 to 2500 nm behind two ultraviolet-screening outer skins.

@testset "ScreenedLeaf" begin
    idx(λ) = λ - 300 + 1
    rev(λ) = 2501 - λ

    @testset "Energy closes against formulas, table is cached, and invalid inputs are refused" begin
        for FT in (Float32, Float64)
            tol = 12 * eps(FT)
            table = CanopyOptics.screened_optics(FT)
            @test table === CanopyOptics.screened_optics(FT)
            edges = wavelength_to_wavenumber(FT(300):one(FT):FT(2500))
            inner = LeafProspectProProperties{FT}()
            b0 = prospect_budget(inner, table.optics)
            Rs = one(FT) .- CanopyOptics.calctav.(FT(40), table.optics.nᵣ)
            for t375 in (one(FT), FT(0.25))
                leaf = @inferred ScreenedLeaf(inner; skin_transmittance = t375)
                b = @inferred screened_budget(leaf)
                @test all(v -> eltype(v) === FT && length(v) == 2201, values(b))
                @test all(v -> all(x -> isfinite(x) && zero(FT) <= x <= one(FT), v), values(b))
                τ = exp.(-(-log(t375)) .* table.skin)
                R_ref = Rs .+ (b0.reflectance .- Rs) .* τ .^ 2
                T_ref = b0.transmission .* τ .^ 2
                A_ref = one(FT) .- R_ref .- T_ref
                @test maximum(abs.(b.reflectance .- R_ref)) <= tol
                @test maximum(abs.(b.transmission .- T_ref)) <= tol
                @test maximum(abs.(b.absorptance .- A_ref)) <= tol
                @test maximum(abs.(b.inside .- b0.absorptance .* τ)) <= tol
                @test maximum(abs.(b.inside .+ b.skin .- A_ref)) <= tol
                @test all(iszero, b.skin[idx(450):end])
                isone(t375) && @test all(iszero, b.skin)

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
        for bad in (0.0, -0.1, 1.01, NaN, Inf, true, false)
            @test_throws ArgumentError ScreenedLeaf(pro; skin_transmittance = bad)
        end
        a = ScreenedLeaf(pro; skin_transmittance = 0.25)
        b = ScreenedLeaf(pro; skin_transmittance = 0.25f0)
        @test a == b && hash(a) == hash(b)
        @test CanopyOptics.spectral_domain(a) == (1.0e7 / 2500.5, 1.0e7 / 299.5)
    end

    @testset "Beyond 450 nm it matches PROSPECT and holds dry matter below 450 nm" begin
        for FT in (Float32, Float64)
            tol = 12 * eps(FT)
            opt_pro, table = LeafOpticalProperties{FT}(), CanopyOptics.screened_optics(FT)
            @test all(==(opt_pro.Km[51]), table.optics.Km[1:idx(450)])
            @test all(==(opt_pro.Kcbc[51]), table.optics.Kcbc[1:idx(450)])
            @test opt_pro.Km[1] > 10 * table.optics.Km[idx(400)]

            edges_450 = wavelength_to_wavenumber(FT(450):one(FT):FT(2500))
            for inner in (
                LeafProspectProProperties{FT}(), LeafProspectProProperties{FT}(Cm = FT(0.010)),
            ),
                t375 in (one(FT), FT(0.25))

                screened = ScreenedLeaf(inner; skin_transmittance = t375)
                b_s, b_p = screened_budget(screened), prospect_budget(inner, opt_pro)
                for field in (:reflectance, :transmission, :absorptance)
                    @test maximum(
                        abs.(getfield(b_s, field)[idx(450):end] .- getfield(b_p, field)[51:end]),
                    ) <= tol
                end
                @test maximum(abs.(b_s.inside[idx(450):end] .- b_p.absorptance[51:end])) <= tol

                r_s, t_s = leaf_spectrum(screened, edges_450)
                r_p, t_p = leaf_spectrum(inner, edges_450)
                @test maximum(abs.(r_s .- r_p)) <= tol && maximum(abs.(t_s .- t_p)) <= tol
                sh_s, sh_p = leaf_pigment_shares(screened, edges_450),
                    leaf_pigment_shares(inner, edges_450)
                @test maximum(abs.(sh_s.chlorophyll .- sh_p.chlorophyll)) <= tol
                @test maximum(abs.(sh_s.carotenoids .- sh_p.carotenoids)) <= tol
            end
        end
        table64 = CanopyOptics.screened_optics(Float64)
        for k in (table64.optics.Kcab, table64.optics.Kcar)
            @test abs(k[idx(400)] - (2 * k[idx(399)] - k[idx(398)])) / k[idx(400)] < 0.02
        end
    end

    @testset "Skin is constant below 359 nm and stronger screening lowers pigment shares" begin
        table = CanopyOptics.screened_optics(Float64)
        @test table.skin[idx(375)] == 1.0 && all(==(table.skin[idx(359)]), table.skin[1:idx(359)])
        @test table.skin[idx(359)] > table.skin[idx(375)] && all(iszero, table.skin[idx(450):end])

        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        inner = LeafProspectProProperties()
        b_1 = screened_budget(ScreenedLeaf(inner; skin_transmittance = 1.0))
        b_25 = screened_budget(ScreenedLeaf(inner; skin_transmittance = 0.25))
        @test b_25.inside[idx(375)] / b_1.inside[idx(375)] ≈ 0.25
        @test b_25.inside[idx(300)] / b_1.inside[idx(300)] ≈
              b_25.inside[idx(359)] / b_1.inside[idx(359)]
        @test b_25.inside[idx(300)] / b_1.inside[idx(300)] < 0.25

        r_prev, _ = leaf_spectrum(ScreenedLeaf(inner; skin_transmittance = 1.0), edges)
        sh_prev = leaf_pigment_shares(ScreenedLeaf(inner; skin_transmittance = 1.0), edges)
        for t375 in (0.5, 0.25, 0.05)
            leaf = ScreenedLeaf(inner; skin_transmittance = t375)
            r, _ = leaf_spectrum(leaf, edges)
            sh = leaf_pigment_shares(leaf, edges)
            @test sh.chlorophyll[rev(365)] < sh_prev.chlorophyll[rev(365)]
            @test sh.carotenoids[rev(365)] < sh_prev.carotenoids[rev(365)]
            @test all(r .<= r_prev)
            r_prev, sh_prev = r, sh
        end
    end

    @testset "Excitation at 365 over 450 nm reproduces the trial" begin
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        trial_inner = LeafProspectProProperties(
            N = 1.5, Ccab = 40.0, Ccar = 10.0, Canth = 0.5, Cbrown = 0.0, Cm = 0.010,
        )
        function excitation(t375, λ)
            leaf = ScreenedLeaf(trial_inner; skin_transmittance = t375)
            b, sh = screened_budget(leaf), leaf_pigment_shares(leaf, edges)
            return b.absorptance[idx(λ)] * (sh.chlorophyll[rev(λ)] + 0.7 * sh.carotenoids[rev(λ)])
        end
        @test isapprox(excitation(1.0, 365) / excitation(1.0, 450), 1.05; atol = 0.02)
        @test isapprox(excitation(0.25, 365) / excitation(0.25, 450), 0.20; atol = 0.02)
    end

    @testset "ForwardDiff derivatives agree with finite differences" begin
        edges = wavelength_to_wavenumber(300.0:1.0:2500.0)
        uv_band, h = [25000.0; 33333.33;;], 1.0e-5

        f_share(t) = leaf_pigment_shares(
            ScreenedLeaf(LeafProspectProProperties(); skin_transmittance = t), edges,
        ).chlorophyll[rev(365)]
        d_share = ForwardDiff.derivative(f_share, 0.25)
        @test isfinite(d_share) && d_share > 0
        @test isapprox(d_share, (f_share(0.25 + h) - f_share(0.25 - h)) / (2 * h); rtol = 1e-6)
        d_one = ForwardDiff.derivative(f_share, 1.0)
        @test isfinite(d_one) && d_one > 0
        @test isapprox(d_one, (f_share(1.0) - f_share(1.0 - h)) / h; rtol = 1e-4)

        f_band(t) = only(band_average(
            leaf_spectrum(ScreenedLeaf(LeafProspectProProperties(); skin_transmittance = t),
                edges)[1],
            edges, uv_band, FlatWeight(),
        ))
        d_band = ForwardDiff.derivative(f_band, 0.5)
        @test isfinite(d_band) && d_band > 0
        @test isapprox(d_band, (f_band(0.5 + h) - f_band(0.5 - h)) / (2 * h); rtol = 1e-5)

        f_cab(cab) = begin
            leaf = ScreenedLeaf(LeafProspectProProperties(Ccab = cab); skin_transmittance = 0.25)
            screened_budget(leaf).absorptance[idx(365)] *
                leaf_pigment_shares(leaf, edges).chlorophyll[rev(365)]
        end
        d_cab = ForwardDiff.derivative(f_cab, 40.0)
        @test isfinite(d_cab) && d_cab > 0
        @test isapprox(d_cab, (f_cab(40.0 + h) - f_cab(40.0 - h)) / (2 * h); rtol = 1e-5)
    end
end
