using Test, ForwardDiff, LinearAlgebra, CanopyOptics, Unitful

function excitation_path_reference(p)
    a1, a2, t1, t2, ti, ef, eb, qf, qb=p
    tau1=exp(-a1)
    tau2=exp(-a2)
    Q=zeros(eltype(p), 4, 4)
    Q[2, 1]=(1-t1)*tau1
    Q[1, 2]=(1-ti)*tau1
    Q[4, 2]=ti*tau2
    Q[1, 3]=ti*tau1
    Q[4, 3]=(1-ti)*tau2
    Q[3, 4]=(1-t2)*tau2
    v=(I-Q)\[zero(qf), ef*qf*tau1, eb*qb*tau2, zero(qf)]
    F1=ef*qf+(1-t1)*v[1]
    G1=(1-ti)*v[2]+ti*v[3]
    F2=ti*v[2]+(1-ti)*v[3]
    G2=eb*qb+(1-t2)*v[4]
    [(1-ef)*qf+t1*v[1], (1-eb)*qb+t2*v[4],
        (F1+G1)*(-expm1(-a1)), (F2+G2)*(-expm1(-a2)), F1, F2, G1, G2]
end
function excitation_actual(p)
    d=plate_excitation(DorsiventralPlateEscape(p[1:5]...), p[6:end]...)
    [d.outgoing_front, d.outgoing_back, d.absorbed..., d.forward..., d.backward...]
end
@testset "Plate excitation paths and derivatives" begin
    for FT in (Float32, Float64)
        tol=FT==Float32 ? 2e-5 : 2e-11
        for a in (0, 1e-8, 0.3, 4), ti in (0.4, 1.0), q in ((1, 0), (0, 1), (0.7, 0.3), (0, 0))
            p=FT[a, 0.2, 0.45, 0.5, ti, 0.9, 0.85, q...]
            @test excitation_actual(p) ≈ excitation_path_reference(p) rtol=tol atol=tol
            J=ForwardDiff.jacobian(excitation_actual, p)
            @test J ≈ ForwardDiff.jacobian(excitation_path_reference, p) rtol=tol atol=tol
            @test sum(excitation_actual(p)[1:4]) ≈ sum(q) rtol=tol atol=tol
            target=zeros(FT, 9)
            target[8:9].=1
            @test vec(sum(J[1:4, :]; dims = 1)) ≈ target atol=tol
        end
        reg(p) =
            let d=plate_excitation(RegularPlateEscape(p[1], p[2]), p[3], p[3], p[4], p[5])
                [d.outgoing_front, d.outgoing_back, sum(d.absorbed)]
            end
        split(p) =
            excitation_actual([p[1]/2, p[1]/2, p[2], p[2], one(p[1]), p[3], p[3], p[4], p[5]])
        for a in (0, 1e-8, 0.7)
            p=FT[a, 0.5, 0.9, 0.8, 0.2]
            @test reg(p) ≈ [split(p)[1:2]; sum(split(p)[3:4])] rtol=tol atol=tol
            @test ForwardDiff.jacobian(reg, p) ≈ ForwardDiff.jacobian(
                x->[split(x)[1:2]; sum(split(x)[3:4])], p,
            ) rtol=tol atol=tol
        end
        @test_throws ArgumentError plate_excitation(
            RegularPlateEscape(FT(1), FT(0.5)), FT(-1), FT(1), FT(1), FT(0),
        )
        @test_throws DomainError plate_excitation(
            RegularPlateEscape(FT(0), eps(FT)/100), FT(1), FT(1), FT(1), FT(0),
        )
        @test_throws MethodError plate_excitation(
            RegularPlateEscape(FT(1), FT(0.5)), FT==Float32 ? 1.0 : 1.0f0, FT(1), FT(1), FT(0),
        )
    end
end

@testset "Matched passive leaf geometries" begin
    optics=MultiPigmentOpticalProperties((399.5:5:1004.5)u"nm")
    for FT in (Float32, Float64)
        # Coefficients remain Float64 here; this parity gate is Float64 independently
        # of the scalar excitation tests above, which cover both precisions.
        FT==Float32 && continue
        leaf=LeafMultiPigmentProperties(
            N = 1.0, Cchla = 30.0, Cchlb = 8.0, Ccar = 7.0, Canth = 1.0, Cbrown = 0.1, Cw = 0.01,
            Cm = 0.0,
            Cprot = 0.001, Ccbc = 0.008,
        )
        z1=LeafMultiPigmentProperties(
            N = 1.0, Cchla = 27.0, Cchlb = 6.0, Ccar = 5.0, Canth = 0.9, Cbrown = 0.07, Cw = 0.003,
            Cm = 0.0,
            Cprot = 0.0007, Ccbc = 0.003,
        )
        z2=LeafMultiPigmentProperties(
            N = 1.0, Cchla = 3.0, Cchlb = 2.0, Ccar = 2.0, Canth = 0.1, Cbrown = 0.03, Cw = 0.007,
            Cm = 0.0,
            Cprot = 0.0003, Ccbc = 0.005,
        )
        reg=prospect_budget(leaf, optics, ConeSurface(90.0, 1.0))
        dv=dorsiventral_budget(DorsiventralLeafProperties(z1, z2), optics; hemispherical = true)
        for i in eachindex(optics.nᵣ)
            k=sum(values(constituent_optical_depths(leaf, optics, i)))
            r=diffuse_plate_optics(k, optics.nᵣ[i])
            ex=plate_excitation(
                RegularPlateEscape(r.effective_depth, r.interface_exit_transmission),
                r.interface_entry_transmission, r.interface_entry_transmission, 1.0, 0.0,
            )
            @test [ex.outgoing_front, ex.outgoing_back, sum(ex.absorbed)] ≈ [
                reg.reflectance[i], reg.transmission[i], reg.absorptance[i],
            ] rtol=1e-9 atol=1e-11
            a=sum(values(constituent_optical_depths(
                z1, optics, i,
            )))
            b=sum(values(constituent_optical_depths(z2, optics, i)))
            d=dorsiventral_plate_optics(
                a,
                b,
                optics.nᵣ[i];
                hemispherical = true,
                internal_air_gap = true,
            )
            for (qf, qb, face) in ((1.0, 0.0, dv.adaxial), (0.0, 1.0, dv.abaxial))
                ex=plate_excitation(
                    d.escape, d.adaxial_entry_transmission, d.abaxial_entry_transmission, qf, qb,
                )
                R, T=qf==1 ? (ex.outgoing_front, ex.outgoing_back) :
                     (ex.outgoing_back, ex.outgoing_front)
                @test [R, T, ex.absorbed...] ≈ [
                    face.reflectance[i], face.transmission[i], face.absorptance_palisade[i],
                    face.absorptance_spongy[i],
                ] rtol=1e-9 atol=1e-11
            end
        end
    end
end

@testset "Constituent and antenna active paths" begin
    for FT in (Float32, Float64)
        function selected(p)
            k=(chlorophyll_a = p[1], chlorophyll_b = p[2], carotenoids = p[3], other = p[4])
            q=sum(p[1:4]) # independent manufactured absorbed amount
            r=partition_absorption(HomogeneousAbsorption(), q, k)
            e=antenna_excitation(MultiChlorophyllAntenna(one(p[1]), p[5]), r)
            [e, photosystem_excitation(e, p[6])]
        end
        p=FT[2, 1, 0, 0.5, 0.3, 0.5]
        J=ForwardDiff.jacobian(selected, p)
        @test J[1, :] ≈ FT[1, 1, 0.3, 0, 0, 0]
        @test J[2, :] ≈ FT[0.5, 0.5, 0.15, 0, 0, 3]
        r=partition_absorption(
            HomogeneousAbsorption(), FT(4),
            (chlorophyll_a = FT(2), chlorophyll_b = FT(1), carotenoids = FT(1)),
        )
        @test ForwardDiff.derivative(
            x->antenna_excitation(MultiChlorophyllAntenna(one(FT), x), r), FT(0.3),
        ) ≈ one(FT)
        pooled=partition_absorption(
            HomogeneousAbsorption(), FT(4), (chlorophyll = FT(3), carotenoids = FT(1)),
        )
        @test ForwardDiff.derivative(
            x->antenna_excitation(CarotenoidAntenna(x), pooled), FT(0.3),
        ) ≈ one(FT)
        @test ForwardDiff.derivative(x->photosystem_excitation(FT(10), x), FT(0.5)) == FT(10)
        @test_throws ArgumentError photosystem_excitation(FT(10), FT==Float32 ? 0.5 : 0.5f0)
        q=ForwardDiff.Dual(zero(FT), one(FT))
        bad=partition_absorption(HomogeneousAbsorption(), q, (chlorophyll_a = q,))
        @test !absorption_valid(bad)
    end
end
