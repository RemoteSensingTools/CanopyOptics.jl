using Test, ForwardDiff, FastGaussQuadrature, LinearAlgebra
using CanopyOptics
const CO=CanopyOptics
const emission_nodes, emission_weights = let
    x, w=gausslegendre(64)
    ((x .+ 1) ./ 2, w ./ 2)
end

# Independent quadrature of unnormalized birth density: no production overlaps,
# moments, series or boundary termination formulas are called.
function first_arrivals(a, b, f, g)
    rho=[f*exp(-a*z)+g*exp(-a*(1-z)) for z in emission_nodes]
    normalization=sum(emission_weights .* rho)
    [sum(emission_weights .* rho .* exp.(-b .* emission_nodes)),
        sum(emission_weights .* rho .* exp.(-b .* (1 .- emission_nodes)))]/(2normalization)
end
function regular_reference(p)
    a, b, t, f, g=p
    v=first_arrivals(a, b, f, g)
    q=(1-t)*exp(-b)
    arrivals=[one(q) -q; -q one(q)]\v
    front, back=t .* arrivals
    [front, back, 1-front-back]
end
regular_actual(p) =
    collect(values(leaf_emission_fates(
        RegularPlateEscape(p[2], p[3]), ExponentialBirthProfile(p[1], p[4], p[5]),
    )))

# A four-state boundary-arrival balance provides a separate two-zone oracle.
function dorsiventral_reference(p)
    b1, b2, t1, t2, ti, w1, w2, a1, f1, g1, a2, f2, g2=p
    v1=first_arrivals(a1, b1, f1, g1)*w1/(w1+w2)
    v2=first_arrivals(a2, b2, f2, g2)*w2/(w1+w2)
    q=zeros(eltype(p), 4, 4)
    q[2, 1]=(1-t1)*exp(-b1)
    q[1, 2]=(1-ti)*exp(-b1)
    q[4, 2]=ti*exp(-b2)
    q[1, 3]=ti*exp(-b1)
    q[4, 3]=(1-ti)*exp(-b2)
    q[3, 4]=(1-t2)*exp(-b2)
    arrivals=(I-q)\[v1; v2]
    front=t1*arrivals[1]
    back=t2*arrivals[4]
    [front, back, 1-front-back]
end
dorsiventral_actual(p) =
    collect(values(leaf_emission_fates(
        DorsiventralPlateEscape(p[1:5]...), DorsiventralBirthProfile(p[6:end]...),
    )))

function compare_derivatives(actual, reference, p, FT)
    J=ForwardDiff.jacobian(actual, FT.(p))
    oracle=ForwardDiff.jacobian(reference, Float64.(p))
    tol=FT==Float32 ? 3e-4 : 3e-8
    @test eltype(J)===FT
    @test all(isfinite, J)
    @test isapprox(actual(FT.(p)), reference(Float64.(p)); rtol = tol, atol = tol/10)
    @test all(isapprox.(J, oracle; rtol = tol, atol = tol/10))
    @test maximum(abs, vec(sum(J; dims = 1))) < tol/5
    # Positive interior parameters also have an independent primal FD check.
    h=1e-5
    for j in eachindex(p)
        if p[j]>h && (j!=3 || actual!==regular_actual || p[j]<1-h)
            pp=Float64.(p)
            pm=copy(pp)
            pp[j]+=h
            pm[j]-=h
            # Use the independent oracle, including continuations past t=1,
            # rather than requiring inadmissible negative-depth production calls.
            fd=(reference(pp)-reference(pm))/(2h)
            @test all(isapprox.(J[:, j], fd; rtol = tol, atol = tol/10))
        end
    end
end

@testset "Leaf emission CPU first derivatives" begin
    for FT in (Float32, Float64)
        threshold=sqrt(sqrt(eps(FT)))
        # Independent excitation and emission seeds at zero/equal depths;
        # asymmetric mixtures expose errors hidden by total photon closure.
        for (a, b) in ((0, 0), (0, 0.3), (0.3, 0), (0.7, 0.7), (3, 3), (8, 8), (0.2, 2), (2, 0.2),
            (1-1e-4, 0.4), (1+1e-4, 0.4), (8-1e-3, threshold/2), (8+1e-3, threshold/2),
            (0.5, 0.99threshold), (0.5, 1.01threshold),
            (0.99threshold, 0.4), (1.01threshold, 0.4), (2, 1-1e-4), (2, 1+1e-4))
            compare_derivatives(regular_actual, regular_reference, [a, b, 0.6, 0.85, 0.15], FT)
        end
        @test ForwardDiff.derivative(CO.emission_depth_integral, zero(FT)) == -FT(0.5)
        compare_derivatives(regular_actual, regular_reference, [0.7, 0.7, 1, 0.5, 0.5], FT)
        uniform(b) =
            collect(values(leaf_emission_fates(
                RegularPlateEscape(b, FT(0.6)), UniformBirthProfile(),
            )))
        uniformJ=ForwardDiff.jacobian(p->uniform(p[1]), FT[0])
        @test uniformJ[3, 1] ≈ inv(FT(0.6))-FT(0.5)
        @test uniformJ[1, 1] ≈ -uniformJ[3, 1]/2
        for p in ([0.6, 0.4, 0.45, 0.42, 0.85, 0.75, 0.25, 1.8, 1, 0.05, 0.6, 1, 0.12],
            [0, 0, 0.5, 0.5, 0.5, 0.5, 0.5, 0, 0.85, 0.15, 0, 0.7, 0.3],
            [0.7, 0.7, 0.5, 0.5, 0.5, 0.5, 0.5, 0.7, 0.85, 0.15, 0.7, 0.7, 0.3],
            [1e-6, 0, 0.4, 0.6, 1, 0.7, 0.3, 2, 0.9, 0.1, 0, 0.8, 0.2],
            [log(2)-1e-4, log(2)+1e-4, 0.5, 0.5, 0.5, 0.5, 0.5, 0.7, 0.5, 0.5, 0.7, 0.5, 0.5],
            [log(2)+1e-4, log(2)-1e-4, 0.5, 0.5, 0.5, 0.5, 0.5, 0.7, 0.5, 0.5, 0.7, 0.5, 0.5])
            compare_derivatives(dorsiventral_actual, dorsiventral_reference, p, FT)
        end
        p=FT[0.6, 0.4, 0.45, 0.42, 0.85, 0.75, 0.25, 1.8, 1, 0.05, 0.6, 1, 0.12]
        # Reverse anatomy, including local source orientation in both zones.
        reversal=[2, 1, 4, 3, 5, 7, 6, 11, 13, 12, 8, 10, 9]
        rev(x) = dorsiventral_actual(x[reversal])[[2, 1, 3]]
        @test ForwardDiff.jacobian(rev, p) ≈ ForwardDiff.jacobian(dorsiventral_actual, p)
        # Mixed active/primal objects promote without discarding the active path.
        @test ForwardDiff.derivative(
            a->leaf_emission_fates(
                RegularPlateEscape(FT(0.4), FT(0.6)), ExponentialBirthProfile(a, FT(0.8), FT(0.2)),
            ).front,
            FT(1),
        ) != 0
        @test ForwardDiff.derivative(
            b->leaf_emission_fates(
                RegularPlateEscape(b, FT(0.6)), ExponentialBirthProfile(FT(1), FT(0.8), FT(0.2)),
            ).front,
            FT(0.4),
        ) != 0
        @test ForwardDiff.derivative(
            b->leaf_emission_fates(
                DorsiventralPlateEscape(b, FT(0.4), FT(0.5), FT(0.5)),
                DorsiventralBirthProfile(FT(0.7), FT(0.3)),
            ).front,
            FT(0.4),
        ) != 0
        @test_throws MethodError RegularPlateEscape(
            ForwardDiff.Dual(FT(0.4), one(FT)), FT==Float32 ? 0.6 : 0.6f0,
        )
        @test_throws ArgumentError RegularPlateEscape(FT(0.4), ForwardDiff.Dual(zero(FT), one(FT)))
        @test_throws ArgumentError DorsiventralBirthProfile(
            ForwardDiff.Dual(zero(FT), one(FT)), one(FT),
            zero(FT), zero(FT), zero(FT), zero(FT), one(FT), zero(FT))
        # Feasible boundary limits do not depend on the arbitrary AD seed sign.
        for sign in (-one(FT), one(FT))
            @test isfinite(leaf_emission_fates(
                RegularPlateEscape(ForwardDiff.Dual(zero(FT), sign), one(FT)), UniformBirthProfile(),
            ).reabsorbed)
        end
        for b in (zero(FT), FT(0.7))
            reg(p) =
                collect(values(leaf_emission_fates(
                    RegularPlateEscape(p[1], p[2]), UniformBirthProfile(),
                )))
            slab(p) =
                collect(values(leaf_emission_fates(
                    DorsiventralPlateEscape(p[1]/2, p[1]/2, p[2], p[2], one(p[1])),
                    UniformBirthProfile(),
                )))
            @test ForwardDiff.jacobian(reg, FT[b, 0.5]) ≈ ForwardDiff.jacobian(slab, FT[b, 0.5])
        end
    end
end

@testset "Emission optical preparation derivatives" begin
    for FT in (Float32, Float64)
        reg(p) = collect(values(diffuse_plate_optics(p[1], p[2])))
        dv(p) =
            let o=dorsiventral_plate_optics(p[1], p[2], p[3]; internal_air_gap = true)
                [o.adaxial_effective_depth, o.abaxial_effective_depth, o.adaxial_exit_transmission,
                    o.abaxial_exit_transmission, o.interface_transmission]
            end
        tol=FT==Float32 ? 2e-3 : 2e-6
        for (f, p) in ((reg, [0.4, 1.41]), (reg, [1.1, 1.41]), (dv, [0.6, 0.3, 1.41]))
            J=ForwardDiff.jacobian(f, FT.(p))
            @test eltype(J)===FT && all(isfinite, J)
            for j in eachindex(p)
                h=1e-5
                pp=copy(p)
                pm=copy(p)
                pp[j]+=h
                pm[j]-=h
                fd=(f(pp)-f(pm))/(2h)
                @test all(isapprox.(J[:, j], fd; rtol = tol, atol = tol/20))
            end
        end
        @test ForwardDiff.derivative(
            k->diffuse_plate_optics(k, FT(1.41)).effective_depth, zero(FT),
        ) == FT(2)
        @test ForwardDiff.derivative(
            k->dorsiventral_plate_optics(k, FT(0.4), FT(1.41)).adaxial_effective_depth, zero(FT),
        ) == FT(2)
        wax(n) =
            dorsiventral_plate_optics(
                FT(0.6), FT(0.3), FT(1.41); n_surface_adaxial = n,
            ).adaxial_exit_transmission
        @test isfinite(ForwardDiff.derivative(wax, FT(1.45))) &&
              ForwardDiff.derivative(wax, FT(1.45)) != 0
        rough(s) =
            dorsiventral_plate_optics(
                FT(0.6), FT(0.3), FT(1.41); surface_adaxial = RoughDielectricSurface(s, one(FT)),
            ).adaxial_exit_transmission
        @test isfinite(ForwardDiff.derivative(rough, FT(0.15))) &&
              ForwardDiff.derivative(rough, FT(0.15)) != 0
        # The mixed keyword/surface paths agree with independent primal perturbations.
        wax64(n) =
            dorsiventral_plate_optics(0.6, 0.3, 1.41; n_surface_adaxial = n).adaxial_exit_transmission
        rough64(s) =
            dorsiventral_plate_optics(
                0.6, 0.3, 1.41; surface_adaxial = RoughDielectricSurface(s, 1.0),
            ).adaxial_exit_transmission
        for (f, ref, x) in ((wax, wax64, 1.45), (rough, rough64, 0.15))
            h=1e-5
            @test isapprox(
                ForwardDiff.derivative(f, FT(x)), (ref(x+h)-ref(x-h))/(2h); rtol = tol,
                atol = tol/20,
            )
        end
    end
end
