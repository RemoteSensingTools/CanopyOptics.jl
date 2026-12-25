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
