# How much more often a leaf in a clump is reached from two directions at once, for example from the
# sun and from a viewer, than if both ways were independent. Turbid clumps; the hot spot of single
# leaves is another law.

"""
    AbstractCrownSize

What is known of the size of clumps or crowns. A law implements [`own_crown_gain`](@ref). Built in
are [`IndependentLeaves`](@ref) and [`SmallClumps`](@ref). Without clumps, at the index 1, all are
the same.
"""
abstract type AbstractCrownSize end
"""
    IndependentLeaves()

Two ways from a leaf are independent. In clumps, leaves that are lit are then seen too seldom.
"""
struct IndependentLeaves <: AbstractCrownSize end
"""
    SmallClumps()

Round clumps much smaller than the canopy is deep: two ways from a leaf share its own clump and no
other.
"""
struct SmallClumps <: AbstractCrownSize end

"""
    own_crown_gain(size::AbstractCrownSize, Ω, μ_s, μ_o, dϕ) -> ln C

Return the logarithm of the gain `C` [1] in the clump of a leaf: both ways out are free `C` times as
often as the product of their free shares.

# Arguments
- `size`: what is known of the clumps.
- `Ω`: mean clumping index of all directions [1].
- `μ_s`, `μ_o`: cosines of the zenith angles of both ways [1].
- `dϕ`: azimuth between them [rad].

With the angle `ξ` between both ways and `x = (1 - Ω)² (1 + 2 cos ξ) / 9Ω`

```math
C = 1 + x \\quad (x ≥ 0), \\qquad C = \\frac{1}{1 - x} \\quad (x < 0),
```

so that `C` is positive for every index. For one direction and an index near 1 this is the gain in a
slab of leaves.

# Examples
```jldoctest
julia> own_crown_gain(SmallClumps(), 1.0, 1.0, 0.5, 0.0)
0.0

julia> exp(own_crown_gain(SmallClumps(), 0.5, 0.8, 0.8, 0.0)) ≈ 1 + 0.5^2 / 1.5
true
```
"""
@inline own_crown_gain(::IndependentLeaves, Ω, μ_s, μ_o, dϕ) = zero(Ω * μ_s * μ_o * dϕ)
@inline own_crown_gain(::SmallClumps, Ω, μ_s, μ_o, dϕ) =
    gain_in_clump((1 - Ω)^2 / (3 * Ω), cosine_between(μ_s, μ_o, dϕ))

# The logarithm of the gain, from the gain for one direction less 1, `most`, and the `cosine` of the
# angle between both ways.
@inline function gain_in_clump(most, cosine)
    x = most * (1 + 2 * cosine) / 3
    return _hotspot_value(x) < 0 ? -log1p(-x) : log1p(x)
end

# Cosine of the angle between two ways.
@inline function cosine_between(μ_s, μ_o, dϕ)
    sines = (1 - μ_s^2) * (1 - μ_o^2)
    # Overhead the sine has no derivative in μ.
    return μ_s * μ_o + (_hotspot_value(sines) > 0 ? sqrt(sines) * cos(dϕ) : zero(sines * dϕ))
end
