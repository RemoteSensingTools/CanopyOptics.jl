"""
    AbstractClumping{FT}

Angular clumping model for canopy interception.

Clumping modifies the effective projected area used in gap probability and
extinction calculations:

```math
G_{eff}(μ) = Ω(μ) G(μ).
```

It does not change the leaf or wood scattering matrix `Z`; it changes how often
canopy elements are encountered along a path.
"""
abstract type AbstractClumping{FT<:Real} end

_clumping_parameter_type(args...) = float(promote_type(map(typeof, args)...))

"""
    NoClumping()
    NoClumping{FT}()

Default clumping model with `Ω(μ) = 1`.
"""
struct NoClumping{FT<:Real} <: AbstractClumping{FT} end

NoClumping() = NoClumping{Float64}()

"""
    ConstantClumping(; Ω = 1)
    ConstantClumping(; Ω₀ = 1)

Direction-independent clumping index.

Values `Ω < 1` reduce effective extinction relative to a random leaf
distribution. `Ω = 1` preserves the unclumped Beer-Lambert limit. Values above
one represent more regular spacing and are allowed for completeness.
"""
struct ConstantClumping{FT<:Real} <: AbstractClumping{FT}
    Ω₀::FT
end

function ConstantClumping(; Ω = nothing, Ω₀ = nothing)
    value = Ω === nothing ? (Ω₀ === nothing ? 1.0 : Ω₀) : Ω
    FT = _clumping_parameter_type(value)
    return ConstantClumping{FT}(FT(value))
end

ConstantClumping{FT}(; Ω = nothing, Ω₀ = nothing) where {FT<:Real} = begin
    value = Ω === nothing ? (Ω₀ === nothing ? one(FT) : Ω₀) : Ω
    ConstantClumping{FT}(FT(value))
end

"""
    EmpiricalDirectionalClumping(; Ω₀ = 0.7, c = 2, e = 2)

Simple empirical angular clumping model:

```math
Ω(θ) = \\frac{Ω_0}{Ω_0 + (1 - Ω_0)\\exp(-c θ^e)}, \\qquad θ = \\arccos μ.
```

The default shape gives `Ω(0) = Ω₀` at nadir and approaches one toward the
horizon, where clumping is visually less apparent along the slant path.

This is the form of Campbell & Norman (1998), with `θ` in radians. They use
`c = 2.2` and `e = 3.8 - 0.46 D`, where `D` is the ratio of plant height to width
(as cited in Cammalleri et al. 2010, Hydrol. Earth Syst. Sci. 14, 2643–2659,
Eqs. 8–10); the defaults here are rounder values.
"""
struct EmpiricalDirectionalClumping{FT<:Real} <: AbstractClumping{FT}
    Ω₀::FT
    c::FT
    e::FT
end

function EmpiricalDirectionalClumping(; Ω₀ = 0.7, c = 2.0, e = 2.0)
    FT = _clumping_parameter_type(Ω₀, c, e)
    return EmpiricalDirectionalClumping{FT}(FT(Ω₀), FT(c), FT(e))
end

EmpiricalDirectionalClumping{FT}(; Ω₀ = FT(0.7), c = FT(2), e = FT(2)) where {FT<:Real} =
    EmpiricalDirectionalClumping{FT}(FT(Ω₀), FT(c), FT(e))

const ChenLeblancClumping = EmpiricalDirectionalClumping

@doc """
    ChenLeblancClumping

Alias for [`EmpiricalDirectionalClumping`](@ref). Despite the name it is not the
four-scale model of Chen & Leblanc (1997), which derives gaps from the
arrangement and size of tree crowns, branches and shoots.
""" ChenLeblancClumping

"""
    clumping_index(model, μ)

Evaluate `Ω(μ)` for one direction cosine or an array of direction cosines.
"""
clumping_index(::NoClumping, μ::Real) = one(μ)

clumping_index(model::ConstantClumping, μ::Real) =
    model.Ω₀ + zero(μ)

function clumping_index(model::EmpiricalDirectionalClumping, μ::Real)
    # θ carries no derivative of the parameters: acos has none at μ = 1.
    μₚ = μ + zero(_leaf_base_float(typeof(model.Ω₀)))
    oneμ = one(μₚ)
    μ_clamped = min(max(μₚ, -oneμ), oneμ)
    θ = acos(abs(μ_clamped))
    return model.Ω₀ / (model.Ω₀ + (one(model.Ω₀) - model.Ω₀) *
                       exp(-model.c * θ^model.e))
end

clumping_index(model::AbstractClumping, μ::AbstractArray) =
    clumping_index.(Ref(model), μ)

"""
    effective_G(clumping, G_value, μ)

Apply clumping to a Ross projection factor: `G_eff = Ω(μ) G`.

This helper is intended for propagation/extinction code. Z-matrix construction
should generally keep using the unclumped leaf-angle `G` normalization.
"""
effective_G(model::AbstractClumping, G_value::Real, μ::Real) =
    clumping_index(model, μ) * G_value

effective_G(model::AbstractClumping, G_values::AbstractArray, μ::AbstractArray) =
    effective_G.(Ref(model), G_values, μ)

"""
    hemispheric_clumping(model, projection; quadrature = CanopyQuadrature())

Mean clumping index of isotropic light, for the diffuse and thermal streams of a
two-stream model:

```math
\\bar{Ω} = \\frac{\\int_0^1 Ω(μ) G(μ) dμ}{\\int_0^1 G(μ) dμ}.
```

`projection` is a leaf angle distribution, whose Ross projection [`G`](@ref) is used,
or a function `μ -> G(μ)`. A thin layer of leaf area `dL` takes the share
`2 ∫ (Ω G / μ) μ dμ dL` from an isotropic flux, and `2 ∫ G dμ = 1` for every leaf
angle distribution, so `Ω̄` is the factor on the diffuse interception per leaf area.
It equals the ratio of effective to true leaf area from Miller's integral
`L_e = 2 ∫ -ln P(θ) cosθ sinθ dθ` with the gap probability `P = exp(-Ω G L / cosθ)`.

A direction-independent index is returned as it is. Otherwise the integral uses
`quadrature.n_leaf` Gauss–Legendre nodes in the zenith angle.

# Examples
```jldoctest
julia> hemispheric_clumping(ConstantClumping(Ω = 0.7), spherical_leaves())
0.7

julia> Ω̄ = hemispheric_clumping(EmpiricalDirectionalClumping(Ω₀ = 0.7), μ -> 0.5);

julia> 0.7 < Ω̄ < 1
true
```
"""
hemispheric_clumping(::NoClumping{FT}, projection; kwargs...) where {FT} = one(FT)
hemispheric_clumping(model::ConstantClumping, projection; kwargs...) = model.Ω₀

function hemispheric_clumping(model::AbstractClumping{FT}, projection;
                              quadrature::CanopyQuadrature = CanopyQuadrature()) where {FT}
    BFT = _leaf_base_float(FT)
    θ, w = gauleg(quadrature.n_leaf, zero(BFT), BFT(π) / 2)
    μ = cos.(θ)
    weights = w .* sin.(θ) .* _projection_values(projection, μ, quadrature)
    return sum(clumping_index(model, μ) .* weights) / sum(weights)
end

_projection_values(projection, μ, quadrature) = projection.(μ)
_projection_values(LD::AbstractLeafDistribution, μ, quadrature) = G(μ, LD; quadrature)

@inline _clumping_all_finite(x) = isfinite(x)
@inline _clumping_all_finite(x::ForwardDiff.Dual) =
    _clumping_all_finite(ForwardDiff.value(x)) && all(_clumping_all_finite, ForwardDiff.partials(x))

"""
    CanopyOptics.recollision_denominator(x, Ω)
    CanopyOptics.recollision_denominator(x, complement, Ω)

Evaluate the within-clump recollision denominator ``1 - (1 - Ω) x`` without
cancellation as ``x → 1`` and ``Ω → 0``, staying bit-identical to `1` at `Ω = 1`.

For ``x ≥ 1 - x``, the equivalent form ``(1 - x) + Ω x`` avoids subtracting nearly
equal numbers; passing `complement = 1 - x` directly preserves precision when `1 - x`
is known more accurately than `x` (such as leaf absorptance near conservative
scattering).

# Examples
```jldoctest
julia> CanopyOptics.recollision_denominator(0.8, 1.0) === 1.0
true

julia> CanopyOptics.recollision_denominator(1.0, 0.0, 1.0e-10) === 1.0e-10
true
```
"""
@inline recollision_denominator(x, Ω) = recollision_denominator(x, one(x) - x, Ω)
@inline recollision_denominator(x, complement, Ω) =
    prospect_primal(x) >= prospect_primal(complement) ?
    complement + Ω * x :
    one(x) - (one(Ω) - Ω) * x

"""
    clump_scattering(ρ, τ, Ω_d) -> (; ω_e, δ_e, escape)

Compute effective clump single-scattering albedo `ω_e`, forward-minus-backward
scattering share `δ_e`, and emission escape share `escape` for within-clump
recollision.

Light leaving a leaf escapes its clump with probability `Ω_d` and meets another leaf
of the same clump with recollision probability `p = 1 - Ω_d`. With single-hit
scattered share `ω = ρ + τ` and forward-minus-backward share `δ = τ - ρ`, summing
repeated hits inside the clump yields

```math
f = \\frac{1}{1 - (1 - Ω_d) ω}, \\qquad
\\text{escape} = Ω_d f, \\qquad
ω_e = Ω_d ω f, \\qquad
δ_e = \\frac{Ω_d δ}{1 - (1 - Ω_d) δ}.
```

Emitted light leaving the clump per unit true leaf area is `j ⋅ escape` for a leaf
source `j`.

The inputs must be finite with `ρ ≥ 0`, `τ ≥ 0`, `ρ + τ ≤ 1`, and `Ω_d ∈ [0, 1]`;
conservative leaves (`ρ + τ = 1`) with `Ω_d = 0` are undefined (`ArgumentError`). At
`Ω_d = 1` the result is bit-identical to `(ω_e = ρ + τ, δ_e = τ - ρ, escape = 1)`.
Black leaves (`ρ = τ = 0`) give `ω_e = δ_e = 0` and `escape = Ω_d`; white leaves
(`ρ + τ = 1`, `Ω_d > 0`) give `ω_e = escape = 1`.

# References
- Smolander, S. & Stenberg, P. (2003). A method to account for shoot scale clumping
  in coniferous canopy reflectance models. *Remote Sensing of Environment*, 88(4),
  363–373.
- Stenberg, P. (2007). Simple analytical formula for calculating average photon
  recollision probability in vegetation canopies. *Remote Sensing of Environment*,
  109(2), 221–224.

# Examples
```jldoctest
julia> s = clump_scattering(0.1, 0.05, 1.0);

julia> (s.ω_e, s.δ_e, s.escape) === (0.1 + 0.05, 0.05 - 0.1, 1.0)
true

julia> clump_scattering(0.0, 0.0, 0.7)
(ω_e = 0.0, δ_e = 0.0, escape = 0.7)

julia> s_white = clump_scattering(0.6, 0.4, 0.7);

julia> (s_white.ω_e, s_white.escape) === (1.0, 1.0)
true
```

See also [`CanopyOptics.recollision_denominator`](@ref), [`hemispheric_clumping`](@ref),
[`clumping_index`](@ref).
"""
@inline function clump_scattering(ρ::Real, τ::Real, Ω_d::Real)
    FT = float(promote_type(typeof(ρ), typeof(τ), typeof(Ω_d)))
    BFT = _leaf_base_float(FT)
    r, t, Ω = convert(FT, ρ), convert(FT, τ), convert(FT, Ω_d)
    _clumping_all_finite(r) && _clumping_all_finite(t) && _clumping_all_finite(Ω) ||
        throw(ArgumentError("Reflectance, transmittance and clumping index must be finite"))
    rp, tp, Ωp = prospect_primal(r), prospect_primal(t), prospect_primal(Ω)
    rp >= zero(BFT) && tp >= zero(BFT) && rp + tp <= one(BFT) ||
        throw(ArgumentError("Reflectance and transmittance must satisfy ρ ≥ 0, τ ≥ 0 and ρ + τ ≤ 1"))
    zero(BFT) <= Ωp <= one(BFT) ||
        throw(ArgumentError("Diffuse clumping index must lie in [0, 1]"))
    ω = r + t
    δ = t - r
    denom_ω = recollision_denominator(ω, Ω)
    prospect_primal(denom_ω) > zero(BFT) ||
        throw(ArgumentError("Within-clump escape is undefined for conservative leaves with Ω_d = 0"))
    denom_δ = recollision_denominator(δ, Ω)
    escape = Ω / denom_ω
    ω_e = ω * escape
    δ_e = Ω * δ / denom_δ
    return (; ω_e, δ_e, escape)
end
