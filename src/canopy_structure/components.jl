"""
    CanopyComponent(scatterer, LAD, area_index; clumping = nothing)
    CanopyComponent(; scatterer, LAD, area_index, clumping = nothing)

One canopy scattering population.

`scatterer` is a canopy scattering model such as
[`BiLambertianCanopyScattering`](@ref) or
[`LambertianWoodCanopyScattering`](@ref), `LAD` is that population's element
angle distribution, and `area_index` is its one-sided area index: LAI for
leaves, WAI/BAI for woody material. Optional per-component clumping is used by
[`bulk_G`](@ref), and by the mixed Z matrices and [`bulk_albedo`](@ref) when they are
called with `clumped = true`.
"""
struct CanopyComponent{FT<:Real,S<:AbstractCanopyScatteringType,
                       LD<:AbstractLeafDistribution,C<:AbstractClumping}
    scatterer::S
    LAD::LD
    area_index::FT
    clumping::C
end

_clumping_ft(::AbstractClumping{FT}) where {FT} = FT

# Float type for a LeafDistribution — used in the CanopyComponent
# promotion below so a Float32 LAD + Float32 scatterer + Float32
# area_index does not silently get cast through Float64.
_lad_ft(::AbstractLeafDistribution{FT}) where {FT} = FT

function CanopyComponent(scatterer::AbstractCanopyScatteringType,
                         LAD::AbstractLeafDistribution,
                         area_index::Real;
                         clumping = nothing)
    # Promote naturally across user-supplied types (scatterer, LAD, area_index,
    # and clumping when provided) so Float32 inputs stay Float32 end-to-end.
    FT = if clumping === nothing
        float(promote_type(_canopy_scattering_ft(scatterer),
                           _lad_ft(LAD),
                           typeof(area_index)))
    else
        float(promote_type(_canopy_scattering_ft(scatterer),
                           _lad_ft(LAD),
                           typeof(area_index),
                           _clumping_ft(clumping)))
    end
    c = clumping === nothing ? NoClumping{FT}() : clumping
    return CanopyComponent{FT,typeof(scatterer),typeof(LAD),typeof(c)}(
        scatterer, LAD, FT(area_index), c)
end

function CanopyComponent(; scatterer, LAD, area_index = nothing,
                         AI = nothing, clumping = nothing)
    area = area_index === nothing ? AI : area_index
    area === nothing && throw(ArgumentError("CanopyComponent needs area_index or AI"))
    return CanopyComponent(scatterer, LAD, area; clumping = clumping)
end

"""
    MixedCanopy(components...)
    MixedCanopy((components...,))

Area-weighted canopy made from multiple scattering populations.

Each component may have its own scatterer, angle distribution, area index, and
clumping model. Z matrices are mixed column-by-column by the light each component
scatters from the incoming stream,

```math
w_c(μ_j) =
\\frac{AI_c G_c(μ_j) ϖ_c}
     {\\sum_d AI_d G_d(μ_j) ϖ_d},
```

where `ϖ_c` is the albedo divided out of the component's own Z: `R + T` for diffuse
components, one for specular components, whose Z carries its own strength. The mixed
Z must be multiplied by the factor [`bulk_albedo`](@ref).

A single component returns its own Z unchanged. If its scatterer is a sum of a
diffuse and a specular part (`a + b`), no common factor belongs to that Z
([`CompositeCanopyScattering`](@ref)); such a component therefore cannot be mixed
with others.

With `clumped = true`, `G_c` becomes `Ω_c(μ_j) G_c(μ_j)` with the component's clumping
model, as in [`bulk_G`](@ref). **The defaults differ:** `bulk_G` has `clumped = true`,
`compute_Z_matrices` and `bulk_albedo` have `clumped = false`. Give all three the same
value; it matters when components clump differently. A clumping index that depends on
direction multiplies only the incoming side, so the scattering
`Ω G ϖ Z` is then not reciprocal; a constant one keeps reciprocity.
"""
struct MixedCanopy{FT<:Real,T<:Tuple} <: AbstractCanopyScatteringType{FT}
    components::T
end

_component_ft(c::CanopyComponent{FT}) where {FT} = FT

function MixedCanopy(components::CanopyComponent...)
    isempty(components) && throw(ArgumentError("MixedCanopy needs at least one component"))
    FT = promote_type(map(_component_ft, components)...)
    return MixedCanopy{FT,typeof(components)}(components)
end

MixedCanopy(components::Tuple) = MixedCanopy(components...)

"""
    component_G(component, μ; clumped = false, quadrature = CanopyQuadrature())

Projected area for one [`CanopyComponent`](@ref). Set `clumped = true` to apply
the component's clumping model.
"""
function component_G(component::CanopyComponent, μ::AbstractVector; clumped::Bool = false,
                     quadrature::CanopyQuadrature = CanopyQuadrature())
    G_raw = G(μ, component.LAD; quadrature)
    return clumped ? effective_G(component.clumping, G_raw, μ) : G_raw
end

"""
    bulk_G(canopy, μ; clumped = true, quadrature = CanopyQuadrature())

Compute the area-index-weighted canopy projected area:

```math
G_{bulk}(μ) = \\sum_c AI_c G_c(μ),
```

or ``\\sum_c AI_c Ω_c(μ)G_c(μ)`` when `clumped = true`.
"""
function bulk_G(canopy::MixedCanopy, μ::AbstractVector; clumped::Bool = true,
                quadrature::CanopyQuadrature = CanopyQuadrature())
    first_G = component_G(canopy.components[1], μ; clumped = clumped, quadrature)
    FT = promote_type(eltype(first_G), typeof(canopy.components[1].area_index))
    for component in Iterators.drop(canopy.components, 1)
        Gc = component_G(component, μ; clumped = clumped, quadrature)
        FT = promote_type(FT, eltype(Gc), typeof(component.area_index))
    end

    total = similar(μ, FT)
    fill!(total, zero(FT))
    for component in canopy.components
        Gc = component_G(component, μ; clumped = clumped, quadrature)
        @inbounds for i in eachindex(total, Gc)
            total[i] += FT(component.area_index) * FT(Gc[i])
        end
    end
    return total
end

G(μ::AbstractArray, canopy::MixedCanopy; clumped::Bool = false,
  quadrature::CanopyQuadrature = CanopyQuadrature()) =
    bulk_G(canopy, μ; clumped = clumped, quadrature)

"""
    kernel_albedo(scatterer)

Single-scattering albedo that `compute_Z_matrices(scatterer, ...)` divides out of
the returned `Z`: `R + T` for diffuse elements, one for kernels that carry their
own strength. A new scatterer needs this method to take part in a
[`MixedCanopy`](@ref) of several components. Internal: the convention for `Z` may change.
"""
kernel_albedo(mod::BiLambertianCanopyScattering) = mod.R + mod.T
kernel_albedo(mod::LambertianWoodCanopyScattering) = _wood_scattering_reflectance(mod)
kernel_albedo(::SpecularCanopyScattering{FT}) where {FT} = one(FT)

function kernel_albedo(mod::CompositeCanopyScattering)
    ϖ = map(kernel_albedo, mod.components)
    all(==(first(ϖ)), ϖ) || throw(ArgumentError(
        "the parts of this composite scatterer have different albedos divided out of Z, so it has no single albedo"))
    return first(ϖ)
end

"""
    bulk_albedo(canopy, μ; clumped = false, quadrature = CanopyQuadrature(),
                spectral_coordinate = nothing, grid_unit = :nm)

Factor that belongs to the `Z` of a [`MixedCanopy`](@ref) for light incoming along `μ`:

```math
ϖ_{bulk}(μ) = \\frac{\\sum_c AI_c G_c(μ) ϖ_c}{\\sum_c AI_c G_c(μ)}.
```

Column `j` of the mixed `Z` times `bulk_albedo` at `μ_j` is the scattering per
intercepted light. With diffuse components only, the factor is also the
single-scattering albedo of the mixture. With a specular component it is not
(`ϖ_c = 1` there, see [`MixedCanopy`](@ref)): the scattered fraction is then half the
`m = 0` column integral of the product. The factor depends on direction as soon as
components differ in both `ϖ_c` and angle distribution. It is zero for a canopy
that intercepts nothing.

`clumped = true` replaces `G_c` by `Ω_c G_c`. The default is `false`, as for the mixed
`Z` and unlike [`bulk_G`](@ref); use one value for all three.

# Examples
```jldoctest
julia> canopy = TreeCanopy(LAI = 2.0, SAI = 2.0,
                           stem_kwargs = (; R = 0.1, LAD = spherical_leaves()));

julia> bulk_albedo(canopy, [0.5]) ≈ [(0.4 + 0.1) / 2]
true
```
"""
function bulk_albedo(canopy::MixedCanopy, μ::AbstractVector; clumped::Bool = false,
                     quadrature::CanopyQuadrature = CanopyQuadrature(),
                     spectral_coordinate = nothing, grid_unit::Symbol = :nm)
    contributions = map(canopy.components) do c
        ϖ = kernel_albedo(_spectral_scatterer(c.scatterer; spectral_coordinate, grid_unit))
        c.area_index .* ϖ .* component_G(c, μ; clumped, quadrature)
    end
    scattered = .+(contributions...)
    intercepted = bulk_G(canopy, μ; clumped, quadrature)
    return map((s, i) -> iszero(i) ? zero(s) : s / i, scattered, intercepted)
end

#####
##### Convenience constructors for the canonical tree-canopy populations
#####
##### Wraps the existing (scatterer, LAD, area_index) tuple into
##### named helpers — `LeafComponent`, `StemComponent`,
##### `BranchComponent` — that pick sensible defaults for each
##### population and accept overrides on every axis.  Then
##### `TreeCanopy(...)` composes them into a single `MixedCanopy`.
#####

"""
    LeafComponent(; LAI, scatterer = nothing, LAD = nothing,
                  clumping = nothing) -> CanopyComponent

Convenience constructor for the **leaf** scattering population of a
tree canopy.  Defaults to a `BiLambertianCanopyScattering` (reflection
+ transmission, the canonical leaf scatterer) and `spherical_leaves`
(Bonan/Norman default — projection function `G(μ) ≈ 0.5`).  Override
either via kwarg: e.g. `scatterer = some_prospect_driven_scatterer`
or `LAD = planophile_leaves(FT)`.

When `scatterer` and `LAD` are left at their defaults, they are
constructed in the float type of `LAI` — so `LeafComponent(LAI = 3.5f0)`
returns a `CanopyComponent{Float32, ...}` end-to-end, with no silent
Float64 promotion.

`LAI` is the one-sided leaf area index `[m² leaf / m² ground]`.  Must
be non-negative (throws `DomainError` otherwise).

The resulting `CanopyComponent` plugs directly into
[`MixedCanopy`](@ref) and the existing `compute_Z_matrices`,
`bulk_G`, `effective_G` paths — no other call sites change.
"""
function LeafComponent(; LAI::Real,
                      scatterer::Union{AbstractCanopyScatteringType, Nothing} = nothing,
                      LAD::Union{AbstractLeafDistribution, Nothing} = nothing,
                      clumping = nothing)
    LAI ≥ 0 || throw(DomainError(LAI, "LeafComponent: LAI must be non-negative"))
    FT = float(typeof(LAI))
    if scatterer === nothing
        scatterer = BiLambertianCanopyScattering{FT}()
    end
    if LAD === nothing
        LAD = spherical_leaves(_canopy_scattering_ft(scatterer))
    end
    return CanopyComponent(scatterer, LAD, LAI; clumping = clumping)
end

"""
    StemComponent(; SAI, R = 0.25, scatterer = nothing, LAD = nothing,
                  clumping = nothing) -> CanopyComponent

Convenience constructor for the **stem** scattering population.

Stems are modeled as opaque Lambertian (reflection only, no
transmission — the "no T, just R" point) with a default
**erectophile** (mostly vertical) angle distribution.  This captures
the fact that trunks intercept little overhead sun (small G at high
μ) but a lot of low-angle sun (large G at small μ).

`R` may be a scalar (broadband bark albedo) or any
[`AbstractWoodReflectance`](@ref) (e.g. `LUTWoodReflectance` for
band-resolved bark spectra).  The default `R = 0.25` is a broadband
typical mature-bark value (Bonan 2019, *Climate Change and Terrestrial
Ecosystem Modeling*, Table 14.1).  Pass `scatterer = ...` to override
the entire scattering model (rarely needed).

When `scatterer` and `LAD` are left at their defaults, they are
constructed in the float type of `SAI` — so `StemComponent(SAI = 0.9f0)`
returns a `CanopyComponent{Float32, ...}` end-to-end.

`SAI` is the one-sided stem area index `[m² stem / m² ground]`.  Must
be non-negative (throws `DomainError` otherwise).
"""
function StemComponent(; SAI::Real,
                      R = 0.25,
                      scatterer::Union{AbstractCanopyScatteringType, Nothing} = nothing,
                      LAD::Union{AbstractLeafDistribution, Nothing} = nothing,
                      clumping = nothing)
    SAI ≥ 0 || throw(DomainError(SAI, "StemComponent: SAI must be non-negative"))
    FT = float(typeof(SAI))
    if scatterer === nothing
        reflectance = if R isa AbstractWoodReflectance
            R
        else
            ConstantWoodReflectance{FT}(FT(R))
        end
        scatterer = LambertianWoodCanopyScattering(reflectance)
    end
    if LAD === nothing
        LAD = erectophile_leaves(_canopy_scattering_ft(scatterer))
    end
    return CanopyComponent(scatterer, LAD, SAI; clumping = clumping)
end

"""
    BranchComponent(; BAI, R = 0.30, scatterer = nothing, LAD = nothing,
                    clumping = nothing) -> CanopyComponent

Convenience constructor for the **branch** scattering population.

Similar to [`StemComponent`](@ref) but with a default
**plagiophile** (oblique, on-average ~45°-tilted) angle distribution
that represents branches hanging off the main stem at intermediate
inclinations.  The default `R = 0.30` is a broadband typical
younger-bark value, slightly higher than the mature-stem default to
reflect smoother branch bark; override with any
[`AbstractWoodReflectance`](@ref) for band-resolved spectra.

When `scatterer` and `LAD` are left at their defaults, they are
constructed in the float type of `BAI` — so `BranchComponent(BAI = 0.1f0)`
returns a `CanopyComponent{Float32, ...}` end-to-end.

`BAI` is the one-sided branch area index `[m² branch / m² ground]`.
Must be non-negative (throws `DomainError` otherwise).
"""
function BranchComponent(; BAI::Real,
                        R = 0.30,
                        scatterer::Union{AbstractCanopyScatteringType, Nothing} = nothing,
                        LAD::Union{AbstractLeafDistribution, Nothing} = nothing,
                        clumping = nothing)
    BAI ≥ 0 || throw(DomainError(BAI, "BranchComponent: BAI must be non-negative"))
    FT = float(typeof(BAI))
    if scatterer === nothing
        reflectance = if R isa AbstractWoodReflectance
            R
        else
            ConstantWoodReflectance{FT}(FT(R))
        end
        scatterer = LambertianWoodCanopyScattering(reflectance)
    end
    if LAD === nothing
        LAD = plagiophile_leaves(_canopy_scattering_ft(scatterer))
    end
    return CanopyComponent(scatterer, LAD, BAI; clumping = clumping)
end

"""
    TreeCanopy(; LAI, SAI = 0, BAI = 0,
               leaf_kwargs = (;), stem_kwargs = (;), branch_kwargs = (;))
        -> MixedCanopy

One-line constructor for "leaves + stems + branches" tree canopies.
Returns a [`MixedCanopy`](@ref) with up to three
[`CanopyComponent`](@ref)s.

A `SAI` or `BAI` of zero **omits the corresponding component
entirely** — `MixedCanopy` doesn't carry spurious zero-area
populations in its projected-area weighting.  When SAI = BAI = 0 the
result is a single-component `MixedCanopy` whose `bulk_G` matches
the leaf-only `G(μ, ::LeafDistribution)` exactly.

Each population's defaults can be overridden via the `*_kwargs`
NamedTuples, which are spliced into the corresponding
`LeafComponent` / `StemComponent` / `BranchComponent` call.  For
example, to use band-resolved bark reflectance:

```julia
using CanopyOptics
canopy = TreeCanopy(;
    LAI = 4.0,
    SAI = 0.9,
    BAI = 0.1,
    stem_kwargs = (; R = LUTWoodReflectance(
        grid = [400, 800, 2500], R = [0.10, 0.20, 0.45], grid_unit = :nm)),
)
```

The resulting `MixedCanopy` plugs into all existing paths
(`bulk_G`, `compute_Z_matrices`, etc.) and is the recommended way
to construct tree canopies in upstream consumers (RRTMGP,
ClimaLand multi-layer canopies, CanopyColumn).
"""
function TreeCanopy(; LAI::Real,
                   SAI::Real = zero(LAI),
                   BAI::Real = zero(LAI),
                   leaf_kwargs::NamedTuple = (;),
                   stem_kwargs::NamedTuple = (;),
                   branch_kwargs::NamedTuple = (;))
    # Per-component constructors throw `DomainError` on negative
    # inputs.  Reject up front so a negative SAI / BAI never silently
    # collapses to an LAI-only canopy via the `> zero(...)` gating
    # below.
    LAI ≥ 0 || throw(DomainError(LAI, "TreeCanopy: LAI must be non-negative"))
    SAI ≥ 0 || throw(DomainError(SAI, "TreeCanopy: SAI must be non-negative"))
    BAI ≥ 0 || throw(DomainError(BAI, "TreeCanopy: BAI must be non-negative"))
    components = CanopyComponent[]
    push!(components, LeafComponent(; LAI = LAI, leaf_kwargs...))
    if SAI > zero(SAI)
        push!(components, StemComponent(; SAI = SAI, stem_kwargs...))
    end
    if BAI > zero(BAI)
        push!(components, BranchComponent(; BAI = BAI, branch_kwargs...))
    end
    return MixedCanopy(Tuple(components))
end
