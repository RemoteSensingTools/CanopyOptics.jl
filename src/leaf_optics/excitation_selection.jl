"""
    AbstractAntennaSelection

Rule for transferring absorbed constituent photons into an antenna excitation pool.
"""
abstract type AbstractAntennaSelection end

"""
    ChlorophyllOnly()

Transfer only chlorophyll absorption into the antenna pool (requires `:chlorophyll`).
"""
struct ChlorophyllOnly <: AbstractAntennaSelection end

"""
    CarotenoidAntenna(transfer_fraction)

Chlorophyll absorption plus an explicit fraction of carotenoid-absorbed photons
enters the antenna pool. Requires `:chlorophyll` and `:carotenoids` contributions.
The finite fraction in [0,1] is a photon-transfer probability, not an energy
efficiency, PSII allocation or physiological nonphotochemical-quenching rate.
"""
struct CarotenoidAntenna{FT<:Union{AbstractFloat,ForwardDiff.Dual}} <: AbstractAntennaSelection
    transfer_fraction::FT
    function CarotenoidAntenna{FT}(fraction::FT) where {FT<:Union{AbstractFloat,ForwardDiff.Dual}}
        isfinite(prospect_primal(fraction)) && 0 <= prospect_primal(fraction) <= 1 ||
            throw(ArgumentError("carotenoid transfer fraction must be finite and in [0,1]"))
        new{FT}(fraction)
    end
end
CarotenoidAntenna(fraction::FT) where {FT<:Union{AbstractFloat,ForwardDiff.Dual}} = CarotenoidAntenna{FT}(fraction)

"""
    antenna_excitation(selection, partition)

Selected antenna photons in the partition's photon/area units, before photosystem
allocation. Invalid partition status, a missing required pigment name or an invalid
selection returns a typed NaN. Unselected absorption remains in `partition`; it
is not removed from material energy accounting or assigned to a physiological KN.

Custom `AbstractAntennaSelection` types implement `select_absorbed_photons` for a
valid partition, returning a scalar of the same FT. Neither a fixed absorber list
nor a wavelength database is imposed on custom selections.
"""
@inline function antenna_excitation(
    selection::AbstractAntennaSelection,
    partition::AbsorptionPartitionResult,
)
    absorption_valid(partition) || return oftype(partition.total_absorbed, NaN)
    selected = select_absorbed_photons(selection, partition)
    isfinite(prospect_primal(selected)) && 0 <= prospect_primal(selected) <= prospect_primal(partition.total_absorbed) ||
        return oftype(partition.total_absorbed, NaN)
    return selected
end

"""
    select_absorbed_photons(selection, partition)

Extension hook for an antenna selection applied to a valid absorption partition.
Implementations return selected photons with the input FT, or typed NaN for missing
required constituents. Normally call `antenna_excitation`, which checks status and
the returned photon bound. Built-in selections accumulate the smaller selected or
unselected probability before multiplying by photons, using the complementary
probability identity near total selection. This retains zero-pigment and all-selected
limits even if constituent photon amounts have underflowed.
This equivalent probability identity improves rounding without clipping, changing
constituent diagnostics or repairing an optical flux budget.
"""
function select_absorbed_photons end

@inline function complementary_excitation(partition, selected, unselected)
    total = partition.total_absorbed
    return selected <= unselected ? total * selected : total - total * unselected
end

@inline function select_absorbed_photons(
    ::ChlorophyllOnly,
    partition::AbsorptionPartitionResult{FT},
) where {FT}
    fractions = partition.fractions
    haskey(fractions, :chlorophyll) || return FT(NaN)
    partition.status == AbsorptionNoMaterial && return zero(FT)
    selected = fractions.chlorophyll
    unselected = sum(map(keys(fractions), values(fractions)) do name, value
        name === :chlorophyll ? zero(value) : value
    end)
    return complementary_excitation(partition, selected, unselected)
end

@inline function select_absorbed_photons(
    selection::CarotenoidAntenna,
    partition::AbsorptionPartitionResult{FT},
) where {FT}
    fractions = partition.fractions
    haskey(fractions, :chlorophyll) && haskey(fractions, :carotenoids) || return FT(NaN)
    partition.status == AbsorptionNoMaterial && return zero(FT)
    fraction = selection.transfer_fraction
    _leaf_base_float(typeof(fraction)) === _leaf_base_float(FT) ||
        throw(ArgumentError("Antenna selection and absorption must share base precision"))
    selected = fractions.chlorophyll + fraction * fractions.carotenoids
    unselected = sum(
        map(keys(fractions), values(fractions)) do name, value
            name === :chlorophyll ? zero(value) :
            (name === :carotenoids ? (one(fraction)-fraction)*value : value)
        end,
    )
    return complementary_excitation(partition, selected, unselected)
end

function photosystem_excitation(antenna::Union{AbstractFloat,ForwardDiff.Dual},
        fraction::Union{AbstractFloat,ForwardDiff.Dual})
    _leaf_base_float(typeof(antenna)) === _leaf_base_float(typeof(fraction)) ||
        throw(ArgumentError("Antenna photons and allocation must share base precision"))
    photosystem_excitation(promote(antenna,fraction)...)
end

"""
    photosystem_excitation(antenna_photons, allocation_fraction)

Allocate antenna photons to one declared photosystem, with an explicit finite
fraction in [0,1]. Values refer to the same wavelength bin and photon/area units;
the caller chooses and integrates the spectral domain. A PSII allocation is applied
once here, not again in a leaf model receiving the resulting PSII excitation.
Invalid numerical inputs return typed NaN; no empirical fraction is supplied.
Mixed primal/Dual inputs promote within one base floating-point precision; mixed
Float32/Float64 inputs are rejected. Valid zero amplitudes retain their derivatives.
"""
@inline function photosystem_excitation(antenna::FT, fraction::FT) where {FT<:Union{AbstractFloat,ForwardDiff.Dual}}
    isfinite(prospect_primal(antenna)) &&
    prospect_primal(antenna) >= 0 &&
    isfinite(prospect_primal(fraction)) &&
    0 <= prospect_primal(fraction) <= 1 || return FT(NaN)
    return fraction * antenna
end
