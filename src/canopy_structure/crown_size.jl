# How much more often a leaf in a clump is reached from two directions at once, for example from the
# sun and from a viewer, than if both ways were independent. Turbid clumps; the hot spot of single
# leaves is another law.

"""
    AbstractCrownSize

What is known of the size of clumps or crowns. A law implements [`own_crown_gain`](@ref); one that
knows a size also implements [`clumping_towards`](@ref), [`crown_top_gain`](@ref) and
[`other_crowns_gain`](@ref). Built in are [`IndependentLeaves`](@ref), [`SmallClumps`](@ref) and
[`CrownSize`](@ref). Without clumps, at the index 1, all are the same.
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
    CrownSize(; width, depth, overlap = 1.5, top_gain = 0.44)

Crowns at random places, with their diameter `width` and their height `depth` from base to top in
one unit of length. Two ways that are `overlap` crown radii apart [1] begin to meet different
crowns, and `top_gain` [1] is the factor of [`crown_top_gain`](@ref). Both are fitted to random
stands of ellipsoids with an index of 0.5 to 0.8.

# Limits
Errors against light traced through computed crowns, not against measurements, for red fluorescence
seen from above a column (mean / rms over eleven kinds of crowns, sun 25 to 78° from the zenith):

- all directions together +1 / 9 %, 30° from the side of the sun +2 / 9 %, 55° +6 / 12 %;
- nadir −6 / 15 %: 0 / 12 % with the sun at 25 and 48°, −12 / 17 % at 68 and 78°, where
  [`SmallClumps`](@ref) are nearer (+3 / 14 %);
- crowns in groups or around clearings look 4 to 16 % too dark; crowns that keep apart 6 to 12 % too
  bright over all directions, and −8 to +29 % in single views;
- needles in shoots inside crowns look up to 28 % too bright: there part of the index belongs to the
  shoots. For rows the law is poor.
"""
struct CrownSize{FT <: Real} <: AbstractCrownSize
    width::FT
    depth::FT
    overlap::FT
    top_gain::FT
end
function CrownSize(; width, depth, overlap = 1.5, top_gain = 0.44)
    FT = _hotspot_parameter_type(width, depth)
    size = CrownSize{FT}(width, depth, overlap, top_gain)
    min(size.width, size.depth, size.overlap) > 0 && size.top_gain >= 0 ||
        throw(ArgumentError("a crown needs a positive width, depth and overlap, and no negative \
top_gain"))
    return size
end

"""
    clumping_towards(size::AbstractCrownSize, Ω, μ) -> (; index, part)

Return the clumping `index` [1] towards a direction with the cosine `μ` of its zenith angle, from the
mean index `Ω` of all directions, and `part`, the clumped part `1 - index` over `1 - Ω`, which keeps
its derivative at `Ω = 1`.

A longer way through a crown meets more leaves behind each other: with that way over the one at 60°,
`r`, the index is `Ω / (Ω + (1 - Ω) r)`. Against ellipsoids it is right to 0.04; overhead it is 14 to
23 % too low for leaning crowns, spires and stands with clearings. Without a [`CrownSize`](@ref) it
is `Ω` everywhere.

# Examples
```jldoctest
julia> upright = CrownSize(width = 3, depth = 9);

julia> clumping_towards(upright, 0.6, 1.0).index < clumping_towards(upright, 0.6, 0.5).index ≈ 0.6
true
```
"""
@inline clumping_towards(::AbstractCrownSize, Ω, μ) = (; index = Ω, part = one(Ω))
@inline function clumping_towards((; width, depth)::CrownSize, Ω, μ)
    inverse_square(level) = level / width^2 + (1 - level) / depth^2
    # The square of the sine of 60° is 3/4.
    way = sqrt(inverse_square(3 * one(Ω) / 4) / inverse_square(1 - μ^2))
    index = 1 / (1 + (1 / Ω - 1) * way)
    return (; index, part = way * index / Ω)
end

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
slab of leaves. With a [`CrownSize`](@ref) `Ω` and `1 - Ω` are the geometric means of both
directions, and `ξ` is the angle where crowns are made round.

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
@inline function own_crown_gain(size::CrownSize, Ω, μ_s, μ_o, dϕ)
    s, o = clumping_towards(size, Ω, μ_s), clumping_towards(size, Ω, μ_o)
    most = (1 - Ω)^2 * s.part * o.part / (3 * sqrt(s.index * o.index))
    return gain_in_clump(most, ways_apart(size, μ_s, μ_o, dϕ).cosine)
end

"""
    crown_top_gain(size::AbstractCrownSize, Ω, μ_s, μ_o, leafy_depth) -> ln C

Return the logarithm of the gain [1] from the top of a crown to its base, `top_gain (1 - Ω) depth /
leafy_depth`, for a plant with leaves over the `leafy_depth` in the unit of the `size`, and the other
arguments of [`own_crown_gain`](@ref).

In a long crown the leaves at the top are free to both directions and those at the base to neither,
which a column with leaves of one height alike does not know. A correction fitted for such columns;
zero without a [`CrownSize`](@ref).
"""
@inline crown_top_gain(::AbstractCrownSize, Ω, μ_s, μ_o, leafy_depth) =
    zero(Ω * μ_s * μ_o * leafy_depth)
@inline crown_top_gain(size::CrownSize, Ω, μ_s, μ_o, leafy_depth) =
    size.top_gain * both_clumped(size, Ω, μ_s, μ_o) * min(size.depth / leafy_depth, 1)

"""
    other_crowns_gain(size::AbstractCrownSize, Ω, above, μ_s, μ_o, dϕ) -> ln C

Return the logarithm of the gain [1] between the crowns `above` a place, for the other arguments of
[`own_crown_gain`](@ref). `above = (; lai, k_s, k_o, from, height)` has

- `lai`: the area of their leaves [m² m⁻²];
- `k_s`, `k_o`: the extinction of random leaves towards both directions
  ([`canopy_extinction`](@ref)) [1];
- `from`, `height`: where they begin above the place, and how high they are, in the unit of `size`.

Two ways through one crown meet it once and not twice. With `p = 1 - Ω` this gives, for one
direction, `2 p (1 - p / 3)` of `Ω k lai`, at most all of it, and fades as the ways part. Zero
without a [`CrownSize`](@ref).
"""
@inline other_crowns_gain(::AbstractCrownSize, Ω, (; lai, k_s, k_o, from, height), μ_s, μ_o, dϕ) =
    zero(Ω * lai * k_s * k_o * from * height * μ_s * μ_o * dϕ)
@inline function other_crowns_gain(
    size::CrownSize,
    Ω,
    (; lai, k_s, k_o, from, height),
    μ_s,
    μ_o,
    dϕ,
)
    spread = ways_apart(size, μ_s, μ_o, dϕ).spread / size.overlap
    p, apart = both_clumped(size, Ω, μ_s, μ_o), spread * height
    index(μ) = clumping_towards(size, Ω, μ).index
    depth = lai * sqrt(index(μ_s) * k_s * index(μ_o) * k_o)
    fades = _hotspot_value(apart) > 0 ? -expm1(-apart) / apart : one(apart)
    return depth * min(2 * p * (1 - p / 3), 1) * exp(-spread * from) * fades
end

# The part 1 - Ω of two directions, as their geometric mean.
@inline both_clumped(size, Ω, μ_s, μ_o) =
    (1 - Ω) * sqrt(clumping_towards(size, Ω, μ_s).part * clumping_towards(size, Ω, μ_o).part)

# How two ways part where crowns are spheres of radius 1: the cosine of their angle, and their
# distance per height.
@inline function ways_apart((; width, depth)::CrownSize, μ_s, μ_o, dϕ)
    wide, long = 2 / width, 2 / depth
    level_s, level_o = wide * tangent(μ_s), wide * tangent(μ_o)
    way_s, way_o = sqrt(level_s^2 + long^2), sqrt(level_o^2 + long^2)
    cosine = (level_s * level_o * cos(dϕ) + long^2) / (way_s * way_o)
    # In one direction the angle has no derivative.
    _hotspot_value(cosine) < 1 || return (; cosine = one(cosine), spread = zero(cosine * long))
    half_angle = sqrt((1 - cosine) / (1 + cosine))
    return (; cosine, spread = 2 * half_angle * sqrt(way_s * way_o))
end
@inline tangent(μ) = _hotspot_value(μ) < 1 ? sqrt(1 - μ^2) / μ : zero(μ)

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
