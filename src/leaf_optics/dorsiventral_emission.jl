"""
    DorsiventralPlateEscape(adaxial_depth, abaxial_depth, adaxial_transmission, abaxial_transmission[, interface_transmission = 1])

Two-zone dorsiventral internal emission escape kernel with finite nonnegative zone
emission optical depths `adaxial_depth ≥ 0` (palisade / zone 1) and `abaxial_depth ≥ 0`
(spongy / zone 2), internal-to-outside diffuse exit transmission probabilities
`0 < adaxial_transmission ≤ 1` and `0 < abaxial_transmission ≤ 1`, and internal
palisade–spongy boundary transmission `0 < interface_transmission ≤ 1` (default `1`
for an index-matched mesophyll boundary, or `< 1` for an intercellular air-space
interface).

Within-zone single-pass survival is `exp(-b_i)` with isotropic half-space initial
emission (`1/2` toward either boundary of the birth zone). Reabsorption is terminal
with no secondary re-emission, wavelength redistribution, physiological yield, or
directional radiance assumption. Photon conservation `front + back + reabsorbed ≈ 1`
holds to floating-point roundoff without clipping or post-hoc rescaling across normal
and subnormal interface transmissions.

This `isbits` scalar object owns five numeric values, allocates zero memory
on primal evaluation, and runs identically on CPU and CUDA (`Float32`/`Float64`).
CPU first derivatives accept same-base ForwardDiff values. Mixed primal/active
parameters promote; mixed base precisions are rejected. Feasible one-sided
zero-depth/unit-transmission limits retain their tangents. No GPU AD is claimed.
"""
struct DorsiventralPlateEscape{FT <: _EmissionScalar}
    adaxial_depth::FT
    abaxial_depth::FT
    adaxial_transmission::FT
    abaxial_transmission::FT
    interface_transmission::FT
    function DorsiventralPlateEscape{FT}(
        b_ad::FT,
        b_ab::FT,
        t_ad::FT,
        t_ab::FT,
        t_int::FT = one(FT),
    ) where {FT <: _EmissionScalar}
        isfinite(prospect_primal(b_ad)) && prospect_primal(b_ad) >= 0 &&
        isfinite(prospect_primal(b_ab)) && prospect_primal(b_ab) >= 0 ||
            throw(ArgumentError("zone emission depths must be finite and nonnegative"))
        isfinite(prospect_primal(t_ad)) &&
        0 < prospect_primal(t_ad) <= 1 &&
        isfinite(prospect_primal(t_ab)) &&
        0 < prospect_primal(t_ab) <= 1 ||
            throw(ArgumentError("outer interface transmissions must be finite and in (0, 1]"))
        isfinite(prospect_primal(t_int)) && 0 < prospect_primal(t_int) <= 1 ||
            throw(ArgumentError("internal interface transmission must be finite and in (0, 1]"))
        new{FT}(b_ad, b_ab, t_ad, t_ab, t_int)
    end
end

DorsiventralPlateEscape(
    b_ad::FT,
    b_ab::FT,
    t_ad::FT,
    t_ab::FT,
    t_int::FT = one(FT),
) where {FT <: _EmissionScalar} = DorsiventralPlateEscape{FT}(b_ad, b_ab, t_ad, t_ab, t_int)

@inline function _normalize_zone_birth_amplitudes(
    forward::FT,
    backward::FT,
    zone_weight::FT,
) where {FT <: _EmissionScalar}
    isfinite(prospect_primal(forward)) && isfinite(prospect_primal(backward)) &&
    min(prospect_primal(forward), prospect_primal(backward)) >= 0 ||
        throw(ArgumentError("zone birth amplitudes must be finite and nonnegative"))
    scale = max(forward, backward)
    if iszero(prospect_primal(scale))
        # A truly inactive zone is harmless. Activating a zero-weight zone with
        # no defined profile has no unique tangent; do not invent one.
        iszero(zone_weight) && iszero(forward) && iszero(backward) && return (one(FT), zero(FT))
        throw(ArgumentError("active zone with positive weight must have a positive birth amplitude"))
    end
    f, b = forward / scale, backward / scale
    total = f + b
    return (f / total, b / total)
end

@doc raw"""
    DorsiventralBirthProfile(
        adaxial_weight, abaxial_weight,
        adaxial_excitation_depth, adaxial_forward, adaxial_backward,
        abaxial_excitation_depth, abaxial_forward, abaxial_backward,
    )
    DorsiventralBirthProfile(adaxial_weight, adaxial_profile, abaxial_weight, abaxial_profile)
    DorsiventralBirthProfile(adaxial_weight, abaxial_weight)

Two-zone normalized internal photon birth-depth distribution for [`DorsiventralPlateEscape`](@ref).

Local dimensionless depth ``\zeta_i \in [0, 1]`` runs **anatomically adaxial ``\to`` abaxial in both zones**:
- Zone 1 (adaxial / palisade): ``\zeta_1 = 0`` at the outer adaxial epidermis and ``\zeta_1 = 1`` at the
  internal palisade–spongy boundary, with conditional density proportional to
  ``f_1 \exp(-a_1 \zeta_1) + g_1 \exp\bigl(-a_1 (1 - \zeta_1)\bigr)``.
- Zone 2 (abaxial / spongy): ``\zeta_2 = 0`` at the internal palisade–spongy boundary and ``\zeta_2 = 1``
  at the outer abaxial epidermis, with conditional density proportional to
  ``f_2 \exp(-a_2 \zeta_2) + g_2 \exp\bigl(-a_2 (1 - \zeta_2)\bigr)``.

Reversing the anatomical leaf orientation (`adaxial` ``\leftrightarrow`` `abaxial`) therefore maps
``(w_1, a_1, f_1, g_1) \leftrightarrow (w_2, a_2, g_2, f_2)``, swapping `front` and `back` escape
while leaving `reabsorbed` invariant.

The two-argument `DorsiventralBirthProfile(adaxial_weight, abaxial_weight)` constructor
creates a piecewise-uniform birth profile (``a_1 = a_2 = 0``) with normalized zone weights.
Passing [`UniformBirthProfile`](@ref) directly to [`leaf_emission_fates`](@ref) on a
[`DorsiventralPlateEscape`](@ref) weights both zones equally (``(1/2, 1/2)``).
An empty zone may have zero amplitudes only when its weight and amplitudes are
exactly inactive; activating a zone without a defined birth profile is rejected.
"""
struct DorsiventralBirthProfile{FT <: _EmissionScalar} <: AbstractLeafBirthProfile
    adaxial_weight::FT
    abaxial_weight::FT
    adaxial_excitation_depth::FT
    adaxial_forward_fraction::FT
    adaxial_backward_fraction::FT
    abaxial_excitation_depth::FT
    abaxial_forward_fraction::FT
    abaxial_backward_fraction::FT
    function DorsiventralBirthProfile{FT}(
        w_ad::FT,
        w_ab::FT,
        a_ad::FT,
        f_ad::FT,
        b_ad::FT,
        a_ab::FT,
        f_ab::FT,
        b_ab::FT,
    ) where {FT <: _EmissionScalar}
        isfinite(prospect_primal(w_ad)) && isfinite(prospect_primal(w_ab)) &&
        min(prospect_primal(w_ad), prospect_primal(w_ab)) >= 0 ||
            throw(ArgumentError("zone weights must be finite and nonnegative"))
        w_scale = max(w_ad, w_ab)
        prospect_primal(w_scale) > 0 ||
            throw(ArgumentError("at least one zone birth weight must be positive"))
        w1_s, w2_s = w_ad / w_scale, w_ab / w_scale
        w_tot = w1_s + w2_s
        w1, w2 = w1_s / w_tot, w2_s / w_tot

        isfinite(prospect_primal(a_ad)) && prospect_primal(a_ad) >= 0 &&
        isfinite(prospect_primal(a_ab)) && prospect_primal(a_ab) >= 0 ||
            throw(ArgumentError("zone excitation depths must be finite and nonnegative"))

        f1, g1 = _normalize_zone_birth_amplitudes(f_ad, b_ad, w1)
        f2, g2 = _normalize_zone_birth_amplitudes(f_ab, b_ab, w2)
        new{FT}(w1, w2, a_ad, f1, g1, a_ab, f2, g2)
    end
end

DorsiventralBirthProfile(
    w_ad::FT,
    w_ab::FT,
    a_ad::FT,
    f_ad::FT,
    b_ad::FT,
    a_ab::FT,
    f_ab::FT,
    b_ab::FT,
) where {FT <: _EmissionScalar} =
    DorsiventralBirthProfile{FT}(w_ad, w_ab, a_ad, f_ad, b_ad, a_ab, f_ab, b_ab)

DorsiventralBirthProfile{FT}(w_ad::FT, w_ab::FT) where {FT <: _EmissionScalar} =
    DorsiventralBirthProfile{FT}(
        w_ad,
        w_ab,
        zero(FT),
        one(FT),
        zero(FT),
        zero(FT),
        one(FT),
        zero(FT),
    )

DorsiventralBirthProfile(w_ad::FT, w_ab::FT) where {FT <: _EmissionScalar} =
    DorsiventralBirthProfile{FT}(w_ad, w_ab)

DorsiventralBirthProfile(
    w_ad::FT,
    adaxial::ExponentialBirthProfile{FT},
    w_ab::FT,
    abaxial::ExponentialBirthProfile{FT},
) where {FT <: _EmissionScalar} = DorsiventralBirthProfile{FT}(
    w_ad,
    w_ab,
    adaxial.excitation_depth,
    adaxial.forward_fraction,
    adaxial.backward_fraction,
    abaxial.excitation_depth,
    abaxial.forward_fraction,
    abaxial.backward_fraction,
)

DorsiventralBirthProfile(
    w_ad::FT,
    ::UniformBirthProfile,
    w_ab::FT,
    ::UniformBirthProfile,
) where {FT <: _EmissionScalar} = DorsiventralBirthProfile(w_ad, w_ab)

# Single-zone capped reflection/termination step for a photon entering zone i from the
# internal interface toward its outer boundary (transmission t, optical depth b).
# Forms conditional termination branches (e_branch, a_branch) before excursion scaling
# so subnormal outer transmissions t ∈ (0, floatmin(_leaf_base_float(FT))) retain full precision.
@inline function _zone_interface_step(b::FT, t::FT) where {FT}
    r = one(FT) - t
    τ = exp(-b)
    ℓ = -expm1(-b)
    R = r * τ * τ
    A = ℓ * (one(FT) + r * τ)
    E = τ * t
    T = E + A
    e_branch, a_branch = if τ >= inv(FT(2))
        a_scaled = expm1(b) * (one(FT) + r * τ)
        denom = t + a_scaled
        (t / denom, a_scaled / denom)
    elseif t < floatmin(_leaf_base_float(FT))
        up = inv(eps(_leaf_base_float(FT)))
        e_up = τ * (t * up)
        denom = e_up + A * up
        (e_up / denom, (A * up) / denom)
    else
        (E / T, A / T)
    end
    return (; τ, ℓ, r, R, T, e_branch, a_branch)
end

@inline _scaled_pair_product(x::FT, y::FT, s_med::FT, s_max::FT) where {FT} =
    (max(x, y) / s_max) * (min(x, y) / s_med)

@inline function dorsiventral_plate_fates(
    escape::DorsiventralPlateEscape{FT},
    w_1::FT,
    w_2::FT,
    a_1::FT,
    f_1::FT,
    g_1::FT,
    a_2::FT,
    f_2::FT,
    g_2::FT,
) where {FT}
    b_1, b_2 = escape.adaxial_depth, escape.abaxial_depth
    t_1, t_2 = escape.adaxial_transmission, escape.abaxial_transmission
    t_int = escape.interface_transmission
    r_int = one(FT) - t_int
    half = inv(FT(2))

    # Zone 1 (ζ_1 = 0 adaxial outer face, ζ_1 = 1 internal interface)
    same_1, opp_1 = emission_overlaps(a_1, b_1)
    F_10 = (f_1 * same_1 + g_1 * opp_1) * half
    I_10 = (g_1 * same_1 + f_1 * opp_1) * half
    surv_1 = (same_1 + opp_1) * half
    L_10 = emission_first_loss(a_1, b_1, surv_1)
    z1 = _zone_interface_step(b_1, t_1)

    # Zone 2 (ζ_2 = 0 internal interface, ζ_2 = 1 abaxial outer face)
    same_2, opp_2 = emission_overlaps(a_2, b_2)
    I_20 = (f_2 * same_2 + g_2 * opp_2) * half
    B_20 = (g_2 * same_2 + f_2 * opp_2) * half
    surv_2 = (same_2 + opp_2) * half
    L_20 = emission_first_loss(a_2, b_2, surv_2)
    z2 = _zone_interface_step(b_2, t_2)

    # Pre-interface first-excursion arrivals at the internal boundary from each zone
    J_1 = w_1 * (I_10 + z1.r * z1.τ * F_10)
    J_2 = w_2 * (I_20 + z2.r * z2.τ * B_20)

    # Sort (T_1, T_2, t_int) symmetrically via 3 minmax operations so s_max >= s_med >= s_min > 0
    s_a, s_b = minmax(z1.T, z2.T)
    s_b, s_max = minmax(s_b, t_int)
    _, s_med = minmax(s_a, s_b)

    q_12 = _scaled_pair_product(z1.T, z2.T, s_med, s_max)
    q_t1 = _scaled_pair_product(t_int, z1.T, s_med, s_max)
    q_t2 = _scaled_pair_product(t_int, z2.T, s_med, s_max)

    # Subtraction-free termination probabilities in zone 1 vs zone 2; denominators ∈ [1, 3]
    w11 = r_int * q_12 + q_t1 * z2.R
    w12 = q_t2
    denom_1 = w11 + w12

    w21 = q_t1
    w22 = r_int * q_12 + q_t2 * z1.R
    denom_2 = w21 + w22

    W_1 = J_1 * (w11 / denom_1) + J_2 * (w21 / denom_2)
    W_2 = J_1 * (w12 / denom_1) + J_2 * (w22 / denom_2)

    front = w_1 * t_1 * F_10 + W_1 * z1.e_branch
    back = w_2 * t_2 * B_20 + W_2 * z2.e_branch
    reabsorbed =
        (w_1 * (L_10 + z1.r * z1.ℓ * F_10) + w_2 * (L_20 + z2.r * z2.ℓ * B_20)) +
        (W_1 * z1.a_branch + W_2 * z2.a_branch)
    return (; front, back, reabsorbed)
end

@inline function leaf_emission_fates(
    escape::DorsiventralPlateEscape{FT},
    ::UniformBirthProfile,
) where {FT}
    half = inv(FT(2))
    return dorsiventral_plate_fates(
        escape,
        half,
        half,
        zero(FT),
        one(FT),
        zero(FT),
        zero(FT),
        one(FT),
        zero(FT),
    )
end

@inline leaf_emission_fates(
    escape::DorsiventralPlateEscape{FT},
    birth::DorsiventralBirthProfile{FT},
) where {FT} = dorsiventral_plate_fates(
    escape,
    birth.adaxial_weight,
    birth.abaxial_weight,
    birth.adaxial_excitation_depth,
    birth.adaxial_forward_fraction,
    birth.adaxial_backward_fraction,
    birth.abaxial_excitation_depth,
    birth.abaxial_forward_fraction,
    birth.abaxial_backward_fraction,
)

@inline function _single_zone_plate_attenuation(k::FT) where {FT <: _EmissionScalar}
    att = prospect_internal_attenuation(k)
    tau, loss = att.transmission, att.absorptance
    isfinite(prospect_primal(tau)) && 0 < prospect_primal(tau) <= 1 || throw(
        DomainError(
        k,
        "unresolved zone traversal transmission; use higher precision or an independently resolved effective depth",
    ),
    )
    isfinite(prospect_primal(loss)) && 0 <= prospect_primal(loss) <= 1 ||
        throw(DomainError(k, "invalid direct zone traversal absorption"))
    b = loss <= inv(FT(2)) ? -log1p(-loss) : -log(tau)
    return tau, loss, b
end

@doc raw"""
    dorsiventral_plate_optics(
        k_adaxial, k_abaxial, nr;
        surface_adaxial = ConeSurface(40, 1),
        surface_abaxial = ConeSurface(40, 1),
        n_surface_adaxial = nr,
        n_surface_abaxial = nr,
        hemispherical = false,
        internal_air_gap = false,
    )

Host preparation helper mapping finite nonnegative palisade (`k_adaxial`) and spongy
(`k_abaxial`) material optical depths and aqueous mesophyll refractive index ``n_r > 1``
into effective exponential emission depths, outer entry/exit transmissions, internal
palisade–spongy boundary transmission, and a prepared [`DorsiventralPlateEscape`](@ref).

Outer diffuse internal exit transmissions ``t_{\mathrm{exit}} = t_{\mathrm{hem,ext}}(n_{\mathrm{eff}}, \sigma) / n_r^2``
obey isothermal detailed-balance étendue conservation (``n_{\mathrm{eff}} = n_{\mathrm{scale}} \, n_{\mathrm{surface}}``),
supporting both [`ConeSurface`](@ref) and [`RoughDielectricSurface`](@ref) as well as
epicuticular wax refractive indices (`n_surface_adaxial`, `n_surface_abaxial`).
`hemispherical` selects hemispherical (``90^\circ``) vs ``40^\circ``-cone external **entry**
transmission (`adaxial_entry_transmission`, `abaxial_entry_transmission`) for excitation
transport; diffuse internal **exit** transmission is always hemispherical.

For the internal boundary between zones:
- `internal_air_gap = false` (default): `interface_transmission = 1` (unbroken
  index-matched mesophyll boundary, exact two-sublayer slab limit).
- `internal_air_gap = true`: symmetric diffuse mesophyll (``n_r``) ``\to`` intercellular
  air space (``n = 1``) ``\to`` mesophyll (``n_r``) transmission
  ``t_{\mathrm{gap}} = t_{90} / \bigl(n_r^2 (2 - t_{90})\bigr)`` where
  ``t_{90} = \operatorname{calctav}(90^\circ, n_r)``, accounting for multiple internal
  reflections within the air gap.
"""
function dorsiventral_plate_optics(
    k_adaxial::FT,
    k_abaxial::FT,
    nr::FT;
    surface_adaxial::AbstractLeafSurface = ConeSurface{FT}(FT(40), one(FT)),
    surface_abaxial::AbstractLeafSurface = ConeSurface{FT}(FT(40), one(FT)),
    n_surface_adaxial::_EmissionScalar = nr,
    n_surface_abaxial::_EmissionScalar = nr,
    hemispherical::Bool = false,
    internal_air_gap::Bool = false,
) where {FT <: _EmissionScalar}
    promoted = _emission_promote(dorsiventral_plate_optics, k_adaxial, k_abaxial, nr,
        n_surface_adaxial, n_surface_abaxial, zero(_surface_ft(surface_adaxial)),
        zero(_surface_ft(surface_abaxial)))
    if typeof(promoted[1]) !== FT
        return dorsiventral_plate_optics(promoted[1:3]...; surface_adaxial, surface_abaxial,
            n_surface_adaxial = promoted[4], n_surface_abaxial = promoted[5], hemispherical,
            internal_air_gap)
    end
    isfinite(prospect_primal(k_adaxial)) && prospect_primal(k_adaxial) >= 0 &&
    isfinite(prospect_primal(k_abaxial)) && prospect_primal(k_abaxial) >= 0 ||
        throw(ArgumentError("zone material optical depths must be finite and nonnegative"))
    isfinite(prospect_primal(nr)) && prospect_primal(nr) > 1 ||
        throw(ArgumentError("mesophyll refractive index must be finite and greater than one"))
    isfinite(prospect_primal(n_surface_adaxial)) &&
    prospect_primal(n_surface_adaxial) > 1 &&
    isfinite(prospect_primal(n_surface_abaxial)) &&
    prospect_primal(n_surface_abaxial) > 1 ||
        throw(ArgumentError("surface refractive indices must be finite and greater than one"))

    tau_ad, loss_ad, b_ad = _single_zone_plate_attenuation(k_adaxial)
    tau_ab, loss_ab, b_ab = _single_zone_plate_attenuation(k_abaxial)

    surf_ad = surface_interface_optics(
        surface_adaxial,
        one(FT),
        nr;
        hemispherical = hemispherical,
        n_surface = n_surface_adaxial,
    )
    surf_ab = surface_interface_optics(
        surface_abaxial,
        one(FT),
        nr;
        hemispherical = hemispherical,
        n_surface = n_surface_abaxial,
    )
    entry_ad = FT(surf_ad.t_ext)
    exit_ad = FT(surf_ad.t_int_diffuse)
    entry_ab = FT(surf_ab.t_ext)
    exit_ab = FT(surf_ab.t_int_diffuse)

    t_int = if internal_air_gap
        t90 = FT(calctav_smooth(FT(90), nr))
        t90 / (nr * nr * (FT(2) - t90))
    else
        one(FT)
    end

    isfinite(prospect_primal(entry_ad)) &&
    0 < prospect_primal(entry_ad) <= 1 &&
    isfinite(prospect_primal(exit_ad)) &&
    0 < prospect_primal(exit_ad) <= 1 &&
    isfinite(prospect_primal(entry_ab)) &&
    0 < prospect_primal(entry_ab) <= 1 &&
    isfinite(prospect_primal(exit_ab)) &&
    0 < prospect_primal(exit_ab) <= 1 &&
    isfinite(prospect_primal(t_int)) &&
    0 < prospect_primal(t_int) <= 1 || throw(
        DomainError(
        nr,
        "invalid computed interface transmission; nearly matched indices are unsupported",
    ),
    )

    escape = DorsiventralPlateEscape{FT}(b_ad, b_ab, exit_ad, exit_ab, t_int)
    return (;
        adaxial_traversal_transmission = tau_ad,
        adaxial_traversal_absorptance = loss_ad,
        adaxial_effective_depth = b_ad,
        abaxial_traversal_transmission = tau_ab,
        abaxial_traversal_absorptance = loss_ab,
        abaxial_effective_depth = b_ab,
        adaxial_entry_transmission = entry_ad,
        adaxial_exit_transmission = exit_ad,
        abaxial_entry_transmission = entry_ab,
        abaxial_exit_transmission = exit_ab,
        interface_transmission = t_int,
        escape,
    )
end

DorsiventralPlateEscape(
    b1::_EmissionScalar, b2::_EmissionScalar, t1::_EmissionScalar, t2::_EmissionScalar,
) =
    DorsiventralPlateEscape(b1, b2, t1, t2, one(t1))
DorsiventralPlateEscape(
    b1::_EmissionScalar, b2::_EmissionScalar, t1::_EmissionScalar, t2::_EmissionScalar,
    ti::_EmissionScalar,
) =
    DorsiventralPlateEscape(_emission_promote(DorsiventralPlateEscape, b1, b2, t1, t2, ti)...)
DorsiventralBirthProfile(w1::_EmissionScalar, w2::_EmissionScalar) =
    DorsiventralBirthProfile(_emission_promote(DorsiventralBirthProfile, w1, w2)...)
DorsiventralBirthProfile(
    w1::_EmissionScalar, w2::_EmissionScalar, a1::_EmissionScalar, f1::_EmissionScalar,
    g1::_EmissionScalar,
    a2::_EmissionScalar, f2::_EmissionScalar, g2::_EmissionScalar) =
    DorsiventralBirthProfile(_emission_promote(
        DorsiventralBirthProfile,
        w1,
        w2,
        a1,
        f1,
        g1,
        a2,
        f2,
        g2,
    )...)
function DorsiventralBirthProfile(
    w1::_EmissionScalar, p1::ExponentialBirthProfile, w2::_EmissionScalar,
    p2::ExponentialBirthProfile,
)
    DorsiventralBirthProfile(w1, w2, p1.excitation_depth, p1.forward_fraction, p1.backward_fraction,
        p2.excitation_depth, p2.forward_fraction, p2.backward_fraction)
end
DorsiventralBirthProfile(
    w1::_EmissionScalar, ::UniformBirthProfile, w2::_EmissionScalar, ::UniformBirthProfile,
) =
    DorsiventralBirthProfile(w1, w2)
function leaf_emission_fates(escape::DorsiventralPlateEscape, birth::DorsiventralBirthProfile)
    v=_emission_promote(leaf_emission_fates, escape.adaxial_depth, escape.abaxial_depth,
        escape.adaxial_transmission, escape.abaxial_transmission, escape.interface_transmission,
        birth.adaxial_weight, birth.abaxial_weight, birth.adaxial_excitation_depth,
        birth.adaxial_forward_fraction, birth.adaxial_backward_fraction,
        birth.abaxial_excitation_depth,
        birth.abaxial_forward_fraction, birth.abaxial_backward_fraction)
    dorsiventral_plate_fates(DorsiventralPlateEscape(v[1:5]...), v[6:end]...)
end
function dorsiventral_plate_optics(
    k1::_EmissionScalar, k2::_EmissionScalar, nr::_EmissionScalar; kwargs...,
)
    dorsiventral_plate_optics(
        _emission_promote(dorsiventral_plate_optics, k1, k2, nr)...;
        kwargs...,
    )
end

"""
    fractional_plate(k, nr, N)

Symmetric internal-source approximation for one to two diffuse PROSPECT
plates. k is total material depth before division by N. The passive stack
is exact. Factor out the exterior Fresnel surfaces and half a traversal
at each end. The remaining N-1 identical cells each comprise a half
traversal, an air gap and a half traversal. Collapse the symmetric cell
stack into two equal absorbing paths and a lossless central interface.

Use homogeneous pigment partition in each half. The interior source
distribution is a closure assumption for fractional N. At N=1 it splits
one homogeneous path, at N=2 it resolves one gap between equal plates.
"""
function fractional_plate(k::T, nr::T, N::T) where {T <: _EmissionScalar}
    one(T) <= prospect_primal(N) <= T(2) || throw(DomainError(N))
    p = diffuse_plate_optics(k/N, nr)
    a = p.traversal_transmission
    gap = p.interface_exit_transmission / (T(2) - p.interface_entry_transmission)
    s = prospect_plate_stack(a*(one(T)-gap), a*gap, p.traversal_absorptance, N-one(T))
    survival = s.transmission + s.reflectance
    b = (p.effective_depth - log(survival))/T(2)
    t = p.interface_exit_transmission
    escape = DorsiventralPlateEscape(b, b, t, t, s.transmission/survival)
    (; escape, depth = b, entry = p.interface_entry_transmission)
end
