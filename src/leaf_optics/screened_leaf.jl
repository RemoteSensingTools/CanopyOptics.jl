# PROSPECT-PRO leaf from 300 to 2500 nm behind two flavonoid-bearing epidermal skins.
# Skin transmittance attenuates light entering and leaving the mesophyll without altering
# air-cuticle surface reflection.

const SCREENED_MIN_NM = 300
const SCREENED_PROSPECT_MIN_NM = 400
const SCREENED_PHENOLIC_NM = 450
const SCREENED_MAX_NM = 2500
const SCREENED_MIN_NM_EDGE = 299.5
const SCREENED_MAX_NM_EDGE = 2500.5
const SCREENED_MIN_NU_CM = 1.0e7 / SCREENED_MAX_NM_EDGE
const SCREENED_MAX_NU_CM = 1.0e7 / SCREENED_MIN_NM_EDGE
const SCREENED_SURFACE_ANGLE_DEG = 40
const ULTRAVIOLET_PIGMENTS_CSV = joinpath(_PACKAGE_DATA_DIR, "leaf_ultraviolet_pigments.csv")
include_dependency(ULTRAVIOLET_PIGMENTS_CSV)
"Rows from 300 to 449 nm: wavelength [nm], absorption by chlorophyll, by carotenoids (both empty from
400 nm on) and by flavonoids [cm² µg⁻¹]."
const ULTRAVIOLET_PIGMENTS =
    readdlm(ULTRAVIOLET_PIGMENTS_CSV, ','; comments = true, comment_char = '#')

"""
    ScreenedLeaf(leaf::LeafProspectProProperties; flavonoids)
    ScreenedLeaf{FT}(leaf::LeafProspectProProperties; flavonoids)

A PROSPECT-PRO leaf from `300` to `2500 nm` with `flavonoids` [µg cm⁻²] in each of its two outer
skins.

Chlorophyll and carotenoid specific absorption below `400 nm` and rutin flavonoid specific
absorption from `300` to `449 nm` come from `data/leaf_ultraviolet_pigments.csv`; the refractive
index and all other constituents below `400 nm` take their `400 nm` values. Below `450 nm`, bulk
dry matter (`Km`) and carbon-based constituents (`Kcbc`) take their `450 nm` values because what
PROSPECT adds there to them are the phenolics that this leaf holds in its skin. Beyond `450 nm`
the leaf is identical to the PROSPECT-PRO leaf.

`flavonoids` has no default and must be finite and at least `0`. A skin with `27 µg cm⁻²` lets a
quarter of the light at `375 nm` pass; the leaf then uses light of `365 nm` 0.2 times as well as that
of `450 nm`, as measured in woody plants. About `10 µg cm⁻²` agree with the action spectra of oats
and lettuce. Both follow from uptake, not from flavonoids measured in those leaves.

# Fields
- `leaf::LeafProspectProProperties{FT}`: inner PROSPECT-PRO leaf properties.
- `flavonoids::FT`: flavonoid content in each of the two skins [µg cm⁻²].

# Examples
```jldoctest
julia> leaf = ScreenedLeaf(LeafProspectProProperties(); flavonoids = 25.0);

julia> budget = screened_budget(leaf);

julia> length(budget.absorptance) == 2201 &&
       all(budget.inside .+ budget.skin .== budget.absorptance)
true
```
"""
struct ScreenedLeaf{FT <: Real} <: AbstractLeafProperties
    leaf::LeafProspectProProperties{FT}
    flavonoids::FT

    function ScreenedLeaf{FT}(
        leaf::LeafProspectProProperties,
        flavonoids::Real,
    ) where {FT <: Real}
        f = FT(flavonoids)
        p = prospect_primal(f)
        !(flavonoids isa Bool) && isfinite(p) && p >= zero(p) ||
            throw(ArgumentError("flavonoids must be finite and at least 0, got $flavonoids"))
        inner = leaf isa LeafProspectProProperties{FT} ? leaf :
            LeafProspectProProperties{FT}(
                leaf.N, leaf.Ccab, leaf.Ccar, leaf.Canth, leaf.Cbrown,
                leaf.Cw, leaf.Cm, leaf.Cprot, leaf.Ccbc,
            )
        return new{FT}(inner, f)
    end
end

function ScreenedLeaf(leaf::LeafProspectProProperties{FT_L}; flavonoids::Real) where {FT_L}
    FT = float(promote_type(FT_L, typeof(flavonoids)))
    return ScreenedLeaf{FT}(leaf, flavonoids)
end

function ScreenedLeaf{FT}(leaf::LeafProspectProProperties; flavonoids::Real) where {FT <: Real}
    return ScreenedLeaf{FT}(leaf, flavonoids)
end

Base.:(==)(a::ScreenedLeaf, b::ScreenedLeaf) =
    a.leaf == b.leaf && a.flavonoids == b.flavonoids

Base.hash(a::ScreenedLeaf, h::UInt) =
    hash(_canon_zero(a.flavonoids), hash(a.leaf, hash(:ScreenedLeaf, h)))

_leaf_model_eltype(::ScreenedLeaf{FT}) where {FT} = FT

spectral_domain(::ScreenedLeaf) = (SCREENED_MIN_NU_CM, SCREENED_MAX_NU_CM)

@doc raw"""
    screened_budget(leaf::ScreenedLeaf)
    screened_budget(leaf::ScreenedLeaf, optics::LeafOpticalProperties, flavonoid_absorption)

Compute the spectral radiative budget of a [`ScreenedLeaf`](@ref), returning
`(; transmission, reflectance, absorptance, inside, skin)` [1], where `inside + skin == absorptance`
and `reflectance + transmission + inside + skin == 1`.

With the inner leaf solved by [`prospect_budget`](@ref) (``R_0, T_0, A_0``), surface reflectance
``R_s = 1 - t_{\mathrm{alf}}`` (`40°` Stern–Allen cone transmittance), and skin transmittance
``\tau = \exp(-K C)`` for flavonoid specific absorption ``K`` [cm² µg⁻¹] and per-skin content ``C``
[µg cm⁻²]:

```math
R = R_s + (R_0 - R_s)\,\tau^2, \qquad T = T_0\,\tau^2, \qquad
A_{\mathrm{inside}} = A_0\,\tau, \qquad
A_{\mathrm{skin}} = (1 - \tau)\bigl(t_{\mathrm{alf}} + (R_0 - R_s + T_0)\,\tau\bigr).
```

The one-argument method evaluates on the bundled `1 nm` table (`300` to `2500 nm`), where bulk dry
matter (`Km`) and carbon-based constituents (`Kcbc`) below `450 nm` take their `450 nm` values
because what PROSPECT adds there to them are the phenolics that this leaf holds in its skin.
Supports `Float32`, `Float64`, and first-order `ForwardDiff.Dual` inputs in `leaf` and `flavonoids`.
"""
function screened_budget(leaf::ScreenedLeaf{FT}) where {FT}
    table = screened_optics(_leaf_base_float(FT))
    return screened_budget(leaf, table.optics, table.flavonoids)
end

function screened_budget(
    leaf::ScreenedLeaf{FT},
    optics::LeafOpticalProperties,
    flavonoid_absorption::AbstractVector{<:Real},
) where {FT}
    n = length(optics.nᵣ)
    length(flavonoid_absorption) == n || throw(DimensionMismatch(
        "flavonoid_absorption length ($(length(flavonoid_absorption))) " *
        "must match optics length ($n)",
    ))
    nonnegative(x) = isfinite(prospect_primal(x)) && prospect_primal(x) >= zero(prospect_primal(x))
    all(nonnegative, flavonoid_absorption) ||
        throw(ArgumentError("flavonoid absorption coefficients must be finite and nonnegative"))
    inner = prospect_budget(leaf.leaf, optics)
    BFT = _leaf_base_float(FT)
    talf = calctav.(BFT(SCREENED_SURFACE_ANGLE_DEG), optics.nᵣ)
    OutFT = promote_type(
        eltype(inner.reflectance),
        eltype(talf),
        typeof(leaf.flavonoids * zero(eltype(flavonoid_absorption))),
    )
    transmission = Vector{OutFT}(undef, n)
    reflectance = Vector{OutFT}(undef, n)
    absorptance = Vector{OutFT}(undef, n)
    inside = Vector{OutFT}(undef, n)
    skin = Vector{OutFT}(undef, n)
    i0_f = firstindex(flavonoid_absorption)
    @inbounds for i in 1:n
        layer = screened_layer(
            inner.reflectance[i],
            inner.transmission[i],
            inner.absorptance[i],
            talf[i],
            leaf.flavonoids * flavonoid_absorption[i0_f + i - 1],
        )
        transmission[i] = layer.transmission
        reflectance[i] = layer.reflectance
        absorptance[i] = layer.absorptance
        inside[i] = layer.inside
        skin[i] = layer.skin
    end
    return (; transmission, reflectance, absorptance, inside, skin)
end

function leaf_spectrum(leaf::ScreenedLeaf{FT_L}, edges::AbstractVector{<:Real}) where {FT_L}
    _validate_wavenumber_edges(edges)
    OutFT = float(promote_type(FT_L, eltype(edges)))
    BFT = _leaf_base_float(OutFT)
    table, ν_native = prepare_screened_grid(edges, BFT)
    budget = screened_budget(leaf, table.optics, table.flavonoids)
    return _resample_leaf_rt(budget.reflectance, budget.transmission, ν_native, edges, OutFT)
end

function leaf_pigment_shares(leaf::ScreenedLeaf{FT_L}, edges::AbstractVector{<:Real}) where {FT_L}
    _validate_wavenumber_edges(edges)
    OutFT = float(promote_type(FT_L, eltype(edges)))
    BFT = _leaf_base_float(OutFT)
    table, ν_native = prepare_screened_grid(edges, BFT)
    budget = screened_budget(leaf, table.optics, table.flavonoids)
    products = prospect_constituent_coefficients(leaf.leaf, table.optics)
    return _resample_constituent_pigment_shares(
        budget.absorptance, budget.inside, products, ν_native, edges, OutFT,
    )
end

"Apply two flavonoid-bearing skins of optical depth `k_skin` [1] to an inner PROSPECT budget."
@inline function screened_layer(R0, T0, A0, talf, k_skin)
    τ = exp(-k_skin)
    τ2 = τ * τ
    Rs = one(talf) - talf
    R_inner = R0 - Rs
    reflectance = Rs + R_inner * τ2
    transmission = T0 * τ2
    inside = A0 * τ
    skin = -expm1(-k_skin) * (talf + (R_inner + T0) * τ)
    absorptance = inside + skin
    return (; transmission, reflectance, absorptance, inside, skin)
end

"Validate `edges` [cm⁻¹] against the 300–2500 nm domain and return the native table and grid."
function prepare_screened_grid(edges::AbstractVector, ::Type{BFT}) where {BFT <: AbstractFloat}
    e_lo = prospect_primal(first(edges))
    e_hi = prospect_primal(last(edges))
    (e_lo >= SCREENED_MIN_NU_CM && e_hi <= SCREENED_MAX_NU_CM) ||
        _throw_uncovered_grid(e_lo, e_hi, SCREENED_MIN_NU_CM, SCREENED_MAX_NU_CM)
    table = screened_optics(BFT)
    ν_native = wavelength_to_wavenumber(BFT(SCREENED_MIN_NM):one(BFT):BFT(SCREENED_MAX_NM))
    if BFT(e_lo) < ν_native[1]
        ν_native[1] = BFT(e_lo)
    end
    if BFT(e_hi) > ν_native[end]
        ν_native[end] = BFT(e_hi)
    end
    return table, ν_native
end

"Return the optics of the inner leaf from 300 to 2500 nm, every nm, and the absorption by the
flavonoids of a skin [cm² µg⁻¹]."
function screened_optics(::Type{FT}) where {FT <: AbstractFloat}
    pro = _native_prospect_optics(FT)
    below_prospect = SCREENED_PROSPECT_MIN_NM - SCREENED_MIN_NM
    with_phenolics = SCREENED_PHENOLIC_NM - SCREENED_PROSPECT_MIN_NM
    pigment(column, rows) = FT[ULTRAVIOLET_PIGMENTS[row, column] for row in rows]
    held(v) = vcat(fill(v[1], below_prospect), v)
    function without_phenolics(v)
        kept = v[(with_phenolics + 1):end]
        return vcat(fill(kept[1], below_prospect + with_phenolics), kept)
    end
    λ = collect(FT(SCREENED_MIN_NM):one(FT):FT(SCREENED_MAX_NM)) .* u"nm"
    optics = LeafOpticalProperties{FT, typeof(λ)}(λ, held(pro.nᵣ), [pigment(2, 1:below_prospect); pro.Kcab],
        [pigment(3, 1:below_prospect); pro.Kcar], held(pro.Kant), held(pro.Kb), held(pro.Kw),
        without_phenolics(pro.Km), held(pro.Kp), without_phenolics(pro.Kcbc))
    skin = pigment(4, axes(ULTRAVIOLET_PIGMENTS, 1))
    flavonoids = [skin; zeros(FT, length(λ) - length(skin))]
    return (; optics, flavonoids)
end
