# PROSPECT-PRO leaf from 300 to 2500 nm behind two ultraviolet-screening outer skins.
# Skin transmittance attenuates light entering and leaving the mesophyll without altering
# air-cuticle surface reflection.

const SCREENED_MIN_NM, SCREENED_PROSPECT_MIN_NM = 300, 400
const SCREENED_PHENOLIC_NM, SCREENED_MAX_NM = 450, 2500
const SCREENED_MIN_NU_CM, SCREENED_MAX_NU_CM = 1.0e7 / 2500.5, 1.0e7 / 299.5
const SCREENED_SURFACE_ANGLE_DEG = 40
const ULTRAVIOLET_PIGMENTS_CSV = joinpath(_PACKAGE_DATA_DIR, "leaf_ultraviolet_pigments.csv")

"""
    ScreenedLeaf(leaf::LeafProspectProProperties; skin_transmittance)
    ScreenedLeaf{FT}(leaf::LeafProspectProProperties; skin_transmittance)

A PROSPECT-PRO leaf from `300` to `2500 nm` behind two outer skins that each pass
`skin_transmittance` [1] in `(0, 1]` at `375 nm` at normal incidence (no default).

Each skin has optical depth `-log(skin_transmittance) * s(λ)`: `s` is the shape of rutin over its
value at `375 nm` above its peak at `359 nm`, constant below `359 nm` (cinnamic acids fill the
trough; skins pass less UV-B than UV-A), and `0` from `431 nm` on
(`data/leaf_ultraviolet_pigments.csv`, which also holds chlorophyll and carotenoid absorption
below `400 nm`). Refractive index and other inner constituents keep their `400 nm` values below
`400 nm`. Below `450 nm`, bulk dry matter (`Km`) and carbon-based constituents (`Kcbc`) keep their
`450 nm` values because what PROSPECT adds there are the phenolics placed in the skins; beyond
`450 nm` the leaf matches `leaf`.

Limits:
- Light in the skin is counted along the normal. Diffuse light passes less: at `0.25` about `0.21`.
- Reflections between leaf and skin are left out. The light absorbed inside is then 2 % too much for
  a green leaf and 45 % for one with `5 µg cm⁻²` of chlorophyll.
- The wavelengths of flavonoids inside a leaf are not known. At the use of `0.20` at `365 nm` the
  mean from `300` to `400 nm` is `0.31` here and `0.20` to `0.34` with other shapes, over that at
  `450 nm`.
- Skins screened by cinnamic acids alone, as in grasses, are darker below `359 nm` than this shape.
- With the lower dry matter visible light is used up to 1 % better, more in pale or thick leaves.
- A [`CompositeLeaf`](@ref) keeps no pigment shares, as with every other leaf.

Tried against measurements: `0.25` gives the use of `0.20` at `365` over `450 nm` of woody plants;
`0.05` to `0.25` were measured in 37 other species. `0.56` fits the action spectrum of oats within
0.06, `0.63` that of lettuce only beyond `366 nm` (0.15 off at `362 nm`); these two are fits, not
measured skins. Without a skin the use is `1.05`. Birch leaves absorb as measured from `350` to
`400 nm`, goldenrod 0.05 more than the leaf without a skin.

# Fields
- `leaf::LeafProspectProProperties{FT}`: inner PROSPECT-PRO leaf properties.
- `skin_transmittance::FT`: transmittance of one skin at `375 nm` at normal incidence [1].

# Examples
```jldoctest
julia> leaf = ScreenedLeaf(LeafProspectProProperties(); skin_transmittance = 0.25);

julia> budget = screened_budget(leaf);

julia> length(budget.absorptance) == 2201 &&
       all(budget.inside .+ budget.skin .== budget.absorptance)
true
```
"""
struct ScreenedLeaf{FT <: Real} <: AbstractLeafProperties
    leaf::LeafProspectProProperties{FT}
    skin_transmittance::FT

    function ScreenedLeaf{FT}(leaf::LeafProspectProProperties, skin_transmittance::Real) where {
        FT <: Real,
    }
        t = FT(skin_transmittance)
        p = prospect_primal(t)
        !(skin_transmittance isa Bool) && isfinite(p) && zero(p) < p <= one(p) ||
            throw(ArgumentError("skin_transmittance must be in (0, 1], got $skin_transmittance"))
        inner = leaf isa LeafProspectProProperties{FT} ? leaf : LeafProspectProProperties{FT}(
            leaf.N, leaf.Ccab, leaf.Ccar, leaf.Canth, leaf.Cbrown,
            leaf.Cw, leaf.Cm, leaf.Cprot, leaf.Ccbc,
        )
        return new{FT}(inner, t)
    end
end

ScreenedLeaf(leaf::LeafProspectProProperties{FT_L}; skin_transmittance::Real) where {FT_L} =
    ScreenedLeaf{float(promote_type(FT_L, typeof(skin_transmittance)))}(leaf, skin_transmittance)
ScreenedLeaf{FT}(leaf::LeafProspectProProperties; skin_transmittance::Real) where {FT <: Real} =
    ScreenedLeaf{FT}(leaf, skin_transmittance)

Base.:(==)(a::ScreenedLeaf, b::ScreenedLeaf) =
    a.leaf == b.leaf && a.skin_transmittance == b.skin_transmittance
Base.hash(a::ScreenedLeaf, h::UInt) =
    hash(a.skin_transmittance, hash(a.leaf, hash(:ScreenedLeaf, h)))

_leaf_model_eltype(::ScreenedLeaf{FT}) where {FT} = FT
spectral_domain(::ScreenedLeaf) = (SCREENED_MIN_NU_CM, SCREENED_MAX_NU_CM)

@doc raw"""
    screened_budget(leaf::ScreenedLeaf)
    screened_budget(leaf::ScreenedLeaf, optics::LeafOpticalProperties, skin_shape)

Compute `(; transmission, reflectance, absorptance, inside, skin)` [1] for a [`ScreenedLeaf`](@ref),
with inner [`prospect_budget`](@ref) ``R_0, T_0, A_0``, surface reflectance
``R_s = 1 - t_{\mathrm{alf}}``, and ``\tau = \exp(\ln(\tau_{375})\,s)`` for `skin_transmittance`
``\tau_{375}`` and relative optical depth ``s`` [1] (`skin_shape`):

```math
R = R_s + (R_0 - R_s)\,\tau^2, \qquad T = T_0\,\tau^2, \qquad
A_{\mathrm{inside}} = A_0\,\tau, \qquad
A_{\mathrm{skin}} = (1 - \tau)\bigl(t_{\mathrm{alf}} + (R_0 - R_s + T_0)\,\tau\bigr).
```

The one-argument method uses the cached `1 nm` table (`300` to `2500 nm`). Supports `Float32`,
`Float64`, and first-order `ForwardDiff.Dual` inputs.
"""
function screened_budget(leaf::ScreenedLeaf{FT}) where {FT}
    table = screened_optics(_leaf_base_float(FT))
    return screened_budget_core(leaf, table.optics, table.skin, table.talf)
end

screened_budget(
    leaf::ScreenedLeaf, optics::LeafOpticalProperties, skin_shape::AbstractVector{<:Real},
) = screened_budget_core(leaf, optics, skin_shape, nothing)

function leaf_spectrum(leaf::ScreenedLeaf{FT_L}, edges::AbstractVector{<:Real}) where {FT_L}
    _validate_wavenumber_edges(edges)
    OutFT = float(promote_type(FT_L, eltype(edges)))
    table, ν_native = prepare_screened_grid(edges, _leaf_base_float(OutFT))
    budget = screened_budget_core(leaf, table.optics, table.skin, table.talf)
    return _resample_leaf_rt(budget.reflectance, budget.transmission, ν_native, edges, OutFT)
end

function leaf_pigment_shares(leaf::ScreenedLeaf{FT_L}, edges::AbstractVector{<:Real}) where {FT_L}
    _validate_wavenumber_edges(edges)
    OutFT = float(promote_type(FT_L, eltype(edges)))
    table, ν_native = prepare_screened_grid(edges, _leaf_base_float(OutFT))
    budget = screened_budget_core(leaf, table.optics, table.skin, table.talf)
    products = prospect_constituent_coefficients(leaf.leaf, table.optics)
    return _resample_constituent_pigment_shares(
        budget.absorptance, budget.inside, products, ν_native, edges, OutFT,
    )
end

"Evaluate `screened_budget` using cached surface transmittance `talf` when given."
function screened_budget_core(
    leaf::ScreenedLeaf{FT}, optics::LeafOpticalProperties,
    skin_shape::AbstractVector{<:Real}, talf::Union{Nothing, AbstractVector},
) where {FT}
    n = length(optics.nᵣ)
    length(skin_shape) == n || throw(DimensionMismatch(
        "skin_shape length ($(length(skin_shape))) must match optics length ($n)",
    ))
    nonnegative(x) = isfinite(prospect_primal(x)) && prospect_primal(x) >= zero(prospect_primal(x))
    all(nonnegative, skin_shape) ||
        throw(ArgumentError("skin_shape values must be finite and nonnegative"))
    inner = prospect_budget(leaf.leaf, optics)
    BFT = _leaf_base_float(FT)
    depth = zero(leaf.skin_transmittance) - log(leaf.skin_transmittance)
    OutFT = promote_type(eltype(inner.reflectance), typeof(depth * zero(eltype(skin_shape))))
    transmission, reflectance, absorptance, inside, skin = ntuple(_ -> Vector{OutFT}(undef, n), 5)
    i0_s = firstindex(skin_shape)
    @inbounds for i in 1:n
        talf_i = talf === nothing ? calctav(BFT(SCREENED_SURFACE_ANGLE_DEG), optics.nᵣ[i]) : talf[i]
        layer = screened_layer(
            inner.reflectance[i], inner.transmission[i], inner.absorptance[i],
            talf_i, depth * skin_shape[i0_s + i - 1],
        )
        transmission[i], reflectance[i] = layer.transmission, layer.reflectance
        absorptance[i], inside[i], skin[i] = layer.absorptance, layer.inside, layer.skin
    end
    return (; transmission, reflectance, absorptance, inside, skin)
end

"Apply two skins of optical depth `k_skin` [1] to an inner PROSPECT budget."
@inline function screened_layer(R0, T0, A0, talf, k_skin)
    τ = exp(-k_skin)
    τ2 = τ * τ
    Rs = one(talf) - talf
    R_inner = R0 - Rs
    inside = A0 * τ
    skin = -expm1(-k_skin) * (talf + (R_inner + T0) * τ)
    return (; transmission = T0 * τ2, reflectance = Rs + R_inner * τ2,
        absorptance = inside + skin, inside, skin)
end

"Validate `edges` [cm⁻¹] against the 300–2500 nm domain and return the native table and grid."
function prepare_screened_grid(edges::AbstractVector, ::Type{BFT}) where {BFT <: AbstractFloat}
    e_lo, e_hi = prospect_primal(first(edges)), prospect_primal(last(edges))
    (e_lo >= SCREENED_MIN_NU_CM && e_hi <= SCREENED_MAX_NU_CM) ||
        _throw_uncovered_grid(e_lo, e_hi, SCREENED_MIN_NU_CM, SCREENED_MAX_NU_CM)
    ν_native = wavelength_to_wavenumber(BFT(SCREENED_MIN_NM):one(BFT):BFT(SCREENED_MAX_NM))
    BFT(e_lo) < ν_native[1] && (ν_native[1] = BFT(e_lo))
    BFT(e_hi) > ν_native[end] && (ν_native[end] = BFT(e_hi))
    return screened_optics(BFT), ν_native
end

const SCREENED_LOCK = ReentrantLock()
screened_slot(::Type{FT}) where {FT <: AbstractFloat} = Ref{Union{Nothing, NamedTuple{
    (:optics, :skin, :talf),
    Tuple{LeafOpticalProperties{FT, Vector{typeof(one(FT) * u"nm")}}, Vector{FT}, Vector{FT}},
}}}(nothing)
const SCREENED_CACHE = (Float64 = screened_slot(Float64), Float32 = screened_slot(Float32))
screened_cache(::Type{Float64}) = SCREENED_CACHE.Float64
screened_cache(::Type{Float32}) = SCREENED_CACHE.Float32
screened_cache(::Type{<:AbstractFloat}) = nothing

"Return the cached 300 to 2500 nm inner-leaf optics, relative skin shape [1] and `talf`."
function screened_optics(::Type{FT}) where {FT <: AbstractFloat}
    slot = screened_cache(FT)
    slot === nothing && return build_screened_optics(FT)
    return @lock SCREENED_LOCK begin
        table = slot[]
        if table === nothing
            table = build_screened_optics(FT)
            slot[] = table
        end
        table
    end
end

"Build the 300 to 2500 nm inner-leaf optics, relative skin shape [1] and surface transmittance."
function build_screened_optics(::Type{FT}) where {FT <: AbstractFloat}
    pro = _native_prospect_optics(FT)
    below = SCREENED_PROSPECT_MIN_NM - SCREENED_MIN_NM
    phenolic = SCREENED_PHENOLIC_NM - SCREENED_PROSPECT_MIN_NM
    n_uv = below + phenolic
    chl, car, skin_uv = Vector{FT}(undef, below), Vector{FT}(undef, below), Vector{FT}(undef, n_uv)
    row = 0
    for line in eachline(ULTRAVIOLET_PIGMENTS_CSV)
        s = strip(line)
        (isempty(s) || startswith(s, '#')) && continue
        row += 1
        cols = split(s, ',')
        row <= n_uv && length(cols) == 4 && parse(Int, cols[1]) == SCREENED_MIN_NM + row - 1 ||
            throw(ArgumentError("invalid row $row in $ULTRAVIOLET_PIGMENTS_CSV"))
        if row <= below
            chl[row], car[row] = parse(FT, cols[2]), parse(FT, cols[3])
        end
        skin_uv[row] = parse(FT, cols[4])
    end
    row == n_uv || throw(DimensionMismatch("expected $n_uv rows in $ULTRAVIOLET_PIGMENTS_CSV"))
    held(v) = vcat(fill(v[1], below), v)
    without_phenolics(v) = vcat(fill(v[phenolic + 1], n_uv), v[(phenolic + 1):end])
    λ = collect(FT(SCREENED_MIN_NM):one(FT):FT(SCREENED_MAX_NM)) .* u"nm"
    optics = LeafOpticalProperties{FT, typeof(λ)}(
        λ, held(pro.nᵣ), [chl; pro.Kcab], [car; pro.Kcar],
        held(pro.Kant), held(pro.Kb), held(pro.Kw),
        without_phenolics(pro.Km), held(pro.Kp), without_phenolics(pro.Kcbc),
    )
    skin = [skin_uv; zeros(FT, length(λ) - n_uv)]
    talf = FT[calctav(FT(SCREENED_SURFACE_ANGLE_DEG), nr) for nr in optics.nᵣ]
    return (; optics, skin, talf)
end
