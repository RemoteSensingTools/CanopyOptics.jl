# Excitation & Leaf Fluorescence

Inelastic chlorophyll fluorescence optics are factored into three composable stages
that operate on CPU scalars/arrays and `KernelAbstractions` GPU backends without
embedding photosynthetic physiology:

1. **Constituent absorption partitioning** ([`partition_absorption`](@ref)) splits total leaf material absorptance at each excitation wavelength across pigments, water, and dry matter in proportion to their specific optical depths.
2. **Antenna selection & photosystem allocation** ([`antenna_excitation`](@ref), [`photosystem_excitation`](@ref)) converts absorbed spectral photons into photosynthetic antenna absorption (`ChlorophyllOnly`, `CarotenoidAntenna`, `MultiChlorophyllAntenna`) and PSII/PSI excitation rates ready for physiological models such as `LeafPhotosynthesis.jl`.
3. **Internal photon escape & emission spectra** ([`diffuse_plate_optics`](@ref), [`dorsiventral_plate_optics`](@ref), [`leaf_emission_fates`](@ref), [`emission_probabilities`](@ref)) propagate internally emitted fluorescence photons through 1-zone (`RegularPlateEscape`) or 2-zone (`DorsiventralPlateEscape`) mesophyll stacks with exact photon conservation (``f_{\mathrm{front}} + f_{\mathrm{back}} + f_{\mathrm{reabsorbed}} = 1`` for all ``t \in (0, 1]``) and Stokes-valid emission support. A layer-wise [`PiecewiseUniformBirthProfile`](@ref), built by the caller from [`birth_layer_fractions`](@ref) and its own layer yields, carries depth-dependent production through the regular plate.
4. **Several sources and band observation** ([`allocate_excitation`](@ref), [`emission_operators`](@ref), [`band_signal`](@ref)) allocate excitation jointly to any number of named sinks, build one front/back/reabsorbed operator per source and evaluate linear band observations of hemispheric face totals.

```@contents
Pages = ["fluorescence_and_excitation.md"]
Depth = 2
```

## Constituent Absorption Partitioning

```@docs
AbstractAbsorptionPartition
HomogeneousAbsorption
AbsorptionPartitionResult
AbsorptionPartitionStatus
AbsorptionPartitionValid
AbsorptionNoMaterial
AbsorptionInvalidInput
AbsorptionIncompatibleInput
partition_absorption
absorption_valid
```

## Antenna Selection & Photosystem Excitation

```@docs
AbstractAntennaSelection
ChlorophyllOnly
CarotenoidAntenna
MultiChlorophyllAntenna
antenna_excitation
select_absorbed_photons
photosystem_excitation
allocate_excitation
```

## Internal Leaf Photon Escape (1-Zone & 2-Zone Plates)

```@docs
AbstractLeafBirthProfile
UniformBirthProfile
ExponentialBirthProfile
PiecewiseUniformBirthProfile
birth_layer_fractions
DorsiventralBirthProfile
RegularPlateEscape
DorsiventralPlateEscape
diffuse_plate_optics
dorsiventral_plate_optics
leaf_emission_fates
plate_excitation
```

## Conditional Fluorescence Emission Spectra

```@docs
TabulatedPhotonSpectrum
AbstractEmissionSupport
StrictStokes
emission_allowed
emission_probabilities
```

## Emission Operators & Band Observation

```@docs
emission_operators
emission_closure_residual
band_signal
```
