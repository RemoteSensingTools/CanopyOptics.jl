"""
    AbstractHotSpot{FT}

Model for bidirectional hotspot corrections to canopy gap probability.

Hotspot terms are propagation corrections, not leaf scattering matrices: they
modify the joint probability that the solar and viewing paths see the same
canopy gaps.  They should therefore be applied where direct-beam source terms
are assembled, not inside `compute_Z_matrices`.

A model implements [`hotspot_exponent`](@ref); [`hotspot_correction`](@ref) follows from it.
"""
abstract type AbstractHotSpot{FT <: Real} end

_hotspot_parameter_type(args...) = float(promote_type(map(typeof, args)...))
@inline _hotspot_value(x) = x
@inline _hotspot_value(x::ForwardDiff.Dual) = ForwardDiff.value(x)

@doc raw"""
    NoHotSpot()
    NoHotSpot{FT}()

Default model with independent sun and view gaps. The joint gap probability is
``\exp[-(k_s + k_o)L]``.
"""
struct NoHotSpot{FT <: Real} <: AbstractHotSpot{FT} end

NoHotSpot() = NoHotSpot{Float64}()

@doc raw"""
    KuuskHotSpot(; h = 0.1)
    KuuskHotSpot{FT}(; h = FT(0.1))

Kuusk-style hotspot correction with dimensionless size parameter `h`: the
horizontal correlation length of the leaves multiplied by the leaf area density. Larger `h` broadens the hotspot; ``h \le 0``
disables the correction and returns the independent-gap probability.

`h` is not the size `hotspot` of [`foursail`](@ref), which is the correlation
length `s` divided by canopy height. In a uniform canopy of total leaf area index
`lai`, the length `s` corresponds to ``h = s\,\mathrm{LAI}``. 4SAIL also multiplies the
angular distance by ``2/(k_s + k_o)`` to offset longer leaf shadows at large zenith
angles (Verhoef & Bach 2007, Sect. 2.3.4); the same gap probability follows here with

```math
h = s\,\mathrm{LAI}\,(k_s + k_o)/2 .
```
"""
struct KuuskHotSpot{FT <: Real} <: AbstractHotSpot{FT}
    h::FT
end

function KuuskHotSpot(; h = 0.1)
    FT = _hotspot_parameter_type(h)
    return KuuskHotSpot{FT}(FT(h))
end

KuuskHotSpot{FT}(; h = FT(0.1)) where {FT <: Real} =
    KuuskHotSpot{FT}(FT(h))

"""
    LeafSizeHotSpot(size)

Hot spot of leaves whose horizontal correlation length is `size` times the canopy height, as in [`foursail`](@ref). It
does not know the leaf area and has no [`hotspot_correction`](@ref) of its own: pass it through [`view_hotspot`](@ref), which
gives the [`KuuskHotSpot`](@ref) for one sun, view and leaf area. For round leaves of diameter `D` in a canopy of height `H`
the overlap of two circles is met within about 10 % by `size = 4 D / (3π H)`.
"""
struct LeafSizeHotSpot{FT <: Real} <: AbstractHotSpot{FT}
    size::FT
end

@doc raw"""
    canopy_extinction(G_value, μ)

Convert projected area `G_value` (``G(\mu)``) into the directional extinction
coefficient ``k = G(\mu) / \mu`` used by Beer–Lambert canopy gap probabilities.
"""
function canopy_extinction(G_value::Real, μ::Real)
    FT = _hotspot_parameter_type(G_value, μ)
    return FT(G_value) / FT(μ)
end

"""
    hotspot_separation(μ_s, μ_o, dϕ, h)

Angular separation parameter used by the Kuusk hotspot correction:

```math
α = \\frac{1}{h}\\sqrt{\\tan^2 θ_s + \\tan^2 θ_o
    - 2\\tan θ_s\\tan θ_o\\cos Δϕ}.
```
"""
function hotspot_separation(μ_s::Real, μ_o::Real, dϕ::Real, h::Real)
    FT = _hotspot_parameter_type(μ_s, μ_o, dϕ, h)
    μs = FT(μ_s)
    μo = FT(μ_o)
    h′ = FT(h)
    _hotspot_value(h′) <= 0 && return FT(Inf)

    tan_s = _unit_sin_from_cos(μs) / μs
    tan_o = _unit_sin_from_cos(μo) / μo
    return _planar_tan_distance(tan_s, tan_o, FT(dϕ)) / h′
end

"""
    hotspot_correction(model, k_s, k_o, μ_s, μ_o, dϕ, L)

Return the multiplicative correction `C_hs` applied to the independent joint
gap probability. `k_s` and `k_o` are directional extinction coefficients,
`μ_s` and `μ_o` are positive cosines for sun and view paths, `dϕ` is relative
azimuth in radians, and `L` is cumulative LAI or area index.
"""
hotspot_correction(model::AbstractHotSpot, k_s, k_o, μ_s, μ_o, dϕ, L) =
    exp(hotspot_exponent(model, k_s, k_o, μ_s, μ_o, dϕ, L))

"""
    hotspot_exponent(model, k_s, k_o, μ_s, μ_o, dϕ, L)

Return the logarithm [1] of [`hotspot_correction`](@ref), for the same arguments. It stays finite
where a low sun makes the correction itself overflow.
"""
function hotspot_exponent(::NoHotSpot, k_s, k_o, μ_s, μ_o, dϕ, L)
    FT = _hotspot_parameter_type(k_s, k_o, μ_s, μ_o, dϕ, L)
    return zero(FT)
end

function hotspot_exponent(model::KuuskHotSpot, k_s, k_o, μ_s, μ_o, dϕ, L)
    FT = _hotspot_parameter_type(model.h, k_s, k_o, μ_s, μ_o, dϕ, L)
    h = FT(model.h)
    _hotspot_value(h) <= 0 && return zero(FT)

    ks = FT(k_s)
    ko = FT(k_o)
    L′ = FT(L)
    α = hotspot_separation(FT(μ_s), FT(μ_o), FT(dϕ), h)
    αL = α * L′
    root_ksko = sqrt(ks * ko)

    return if _hotspot_value(abs(αL)) < 1e-8
        root_ksko * L′
    else
        root_ksko / α * (one(FT) - exp(-αL))
    end
end

"""
    joint_gap_probability(model, k_s, k_o, μ_s, μ_o, dϕ, L)

Return the full correlated bidirectional gap probability

```math
P_{so}(L) = \\exp[-(k_s + k_o)L] C_{hs}(L).
```

Use [`NoHotSpot`](@ref) for the independent-path Beer-Lambert result.

Hotspot corrections belong in the direct-beam source assembly of the canopy RT
consumer, not in `compute_Z_matrices`. A typical per-layer skeleton is:

```julia
G_s = G([μ_s], LAD)[1]
G_o = G([μ_o], LAD)[1]
k_s = canopy_extinction(G_s, μ_s)
k_o = canopy_extinction(G_o, μ_o)

P_so = joint_gap_probability(hotspot, k_s, k_o, μ_s, μ_o, dϕ, L_cumulative)
P_o  = exp(-k_o * L_cumulative)
direct_source_scale = P_so / P_o
```

The consumer then applies `direct_source_scale` to the direct solar source term
before multiplying by the canopy scattering kernel.
"""
function joint_gap_probability(model::AbstractHotSpot, k_s, k_o,
    μ_s, μ_o, dϕ, L)
    FT = _hotspot_parameter_type(k_s, k_o, μ_s, μ_o, dϕ, L)
    ks = FT(k_s)
    ko = FT(k_o)
    L′ = FT(L)
    # One exponential of the sum: near the horizon each factor alone leaves the range of numbers.
    return exp(hotspot_exponent(model, ks, ko, FT(μ_s), FT(μ_o), FT(dϕ), L′) - (ks + ko) * L′)
end
