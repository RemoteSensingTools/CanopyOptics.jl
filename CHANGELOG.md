# Changelog

## 0.4.4

### Added
- `ScreenedLeaf(leaf::LeafProspectProProperties; flavonoids)` and `screened_budget(leaf[, optics, flavonoid_absorption])`:
  a PROSPECT-PRO leaf from 300 to 2500 nm behind two flavonoid-bearing outer skins (`flavonoids` in
  `µg cm⁻²` per skin, finite and nonnegative, no default). Uses `data/leaf_ultraviolet_pigments.csv`
  for chlorophyll and carotenoids below 400 nm and rutin flavonoids from 300 to 449 nm, holds
  refractive index and other inner constituents below 400 nm at their 400 nm values, and holds bulk
  dry matter (`Km`) and carbon constituents (`Kcbc`) below 450 nm at their 450 nm values because
  what PROSPECT adds there to them are the phenolics placed in the skins. `screened_budget` returns
  `transmission`, `reflectance`, `absorptance`, `inside` and `skin` (`inside + skin == absorptance`).
- `CanopyOptics.spectral_domain`, `leaf_spectrum`, `leaf_pigment_shares` (shares of all absorbed
  light, skins included) and `CompositeLeaf` support for `ScreenedLeaf`, with `Float32`, `Float64`
  and `ForwardDiff` support. Existing PROSPECT leaves keep every bit and all defaults are unchanged.

## 0.4.3

### Fixed
- `joint_gap_probability` near the horizon: the product of a gap probability and a hot-spot gain that both left the range
  of numbers was zero or NaN (single precision from 88°, double from 89.9°). It is now one exponential of their sum.

### Changed
- A hot-spot model of your own must implement `hotspot_exponent`; `hotspot_correction` alone no longer does.

## 0.4.2

### Added
- `CrownSize` with `clumping_towards`, `crown_top_gain` and `other_crowns_gain`: how often leaves in
  crowns of a known size are lit and seen at once, and the clumping index by direction. Its limits,
  against computed crowns, stand in its docstring.

## 0.4.1

### Added
- `AbstractCrownSize` with `SmallClumps`, `IndependentLeaves` and `own_crown_gain`: how much more
  often a leaf in a clump is lit and seen at once than if both were independent.
- `hotspot_exponent`: the logarithm of `hotspot_correction`, finite where a low sun makes the
  correction itself overflow. `hotspot_correction` follows from it with the same bits. A hot-spot
  model of your own should implement `hotspot_exponent`; one that has only `hotspot_correction`
  still works here, but not in the views of CanopyColumn.

## 0.4.0

- **Breaking, names only:** `TreeCanopy`, `LeafComponent`, `StemComponent` and `BranchComponent` take `lai`, `sai`
  and `bai` (were `LAI`, `SAI`, `BAI`).

## 0.3.1

### Added
- `LeafSizeHotSpot(size)` and `view_hotspot`: the hot spot of leaves of a size relative to canopy height, as in 4SAIL.

## 0.3.0

### Changed
- Version bounds: FastGaussQuadrature 1, CUDA 6 and KernelAbstractions 0.10 are allowed beside the
  older versions. The Gauss nodes and weights used at load time (5, 12, 16, 20 and 24 points) are the same bits.

### Added
- `clump_scattering(ρ, τ, Ω_d)` and `CanopyOptics.recollision_denominator(x[, complement], Ω)`
  for within-clump recollision scattering (`ω_e`, `δ_e`) and emission escape (`Ω_d f`).
- `hemispheric_clumping(model, projection)`: the mean of a clumping model over the
  hemisphere, for diffuse and thermal light. Existing results are unchanged.
- `EmpiricalDirectionalClumping` has finite derivatives in its parameters at overhead
  incidence, `μ = 1`.
- Composable pieces for leaf fluorescence from any number of sources (for
  example PSII and PSI): `allocate_excitation(photons, fractions)` allocates
  photons jointly to named sinks with a nonnegative remainder and typed-NaN
  status; `emission_operators(probabilities, fates)` builds one
  front/back/reabsorbed operator per source, with the per-column photon-closure
  diagnostic `emission_closure_residual`; and
  `band_signal(response, operator, produced_photons)` evaluates a linear band
  observation of hemispheric face totals. No spectra, fractions or yields are
  supplied. New documentation page "Several emission sources" explains the two
  allocation conventions (fractions of antenna excitation versus of absorbed
  photons, `a = h*f`).
- State-dependent birth profiles for the regular plate:
  `PiecewiseUniformBirthProfile(weights)` holds normalized weights of `N`
  equal depth layers (uniform birth within a layer), with a closed-form,
  allocation-free `leaf_emission_fates(::RegularPlateEscape, ...)` whose
  first-flight reabsorption is evaluated without cancellation; and
  `birth_layer_fractions(profile, Val(N)[, FT])` returns exact layer integrals
  of an `ExponentialBirthProfile` (or `UniformBirthProfile`). Layer sums and the
  weight normalization use compensated summation, so accuracy and closure do not
  degrade with `N`. Callers multiply the fractions by their own antenna
  excitation, layer allocation and layer yield to model depth-dependent
  production; no allocation or yield is supplied. The documentation separates
  allocation from yield and covers several illuminations, back illumination and
  the limits of the layer representation. The two-zone escape is not covered.
  The regular-plate reflection closure is shared between birth profiles;
  existing results are bit-for-bit unchanged.
- Conservative `plate_excitation` for regular and two-zone plates, returning
  photon absorption and raw within-zone excitation intensities. Pigment partition
  and antenna/photosystem allocation now preserve CPU ForwardDiff sensitivities.
- CPU first derivatives for regular-plate and two-zone dorsiventral emission
  escape, birth profiles and optical preparation, with same-base primal/Dual
  promotion, stable zero/equal-depth limits, and independent photon-path tests.
  See `docs/emission_derivatives.md` for physical and numerical scope.
- Microwave dielectric model for fresh leaves
  (`LeafUlabyElRayes1987` + `dielectric` method) and exported
  `AbstractMaterial`, `AbstractWater`, `AbstractSoil`,
  `AbstractVegetation`, `SoilMW` traits and types.
- Canonical docstring on `foursail!` documenting both the in-place
  vector and batched-matrix dispatch shapes and citing Verhoef
  (1984); resolves the unresolved `@ref foursail!` Documenter
  warning.
- README quickstart, abstract, install block, citation block, and
  microwave-direction note. Fixed badge link (was pointing at
  `vSmartMOM.jl`).

### Changed
- Public `dielectric(...)` methods now throw `ArgumentError` instead
  of `AssertionError` for out-of-range inputs (water, ice, soil,
  leaf). Consumers that explicitly catch `AssertionError` need to
  switch.

### Fixed
- `SpecularCanopyScattering`: `compute_reflection`, `compute_reflection_mueller`
  and `compute_Z_matrices` use the density of leaf normals per solid angle
  (`g_L / sin θ_L`), and `Z` carries the factor `1/π`. A perfect mirror now
  returns all intercepted light. Earlier specular `Z` was up to 2.8 times too
  strong in the column integral, with a different angular shape. Leaves within
  2.33e-3 rad of the horizontal share their mean density of normals (a numerical
  floor that keeps their area).
- `dorsiventral_budget` and `single_slab_dorsiventral_budget`: light entering a
  leaf with `1 <= N < 2` from below leaves through the lower face, so
  `R + T + A = 1` also holds when the two faces differ.
- `compute_Z_matrices(::MixedCanopy)` weights its components by the light they
  scatter (area index, projection and albedo). Results change for components of
  unequal albedo. New `bulk_albedo(canopy, μ)` gives the factor that belongs to
  the mixed `Z`.
- **Change of behaviour:** `compute_Z_matrices(::MixedCanopy)` now includes the
  clumping of the components in its weights, as `bulk_G` and `bulk_albedo` do.
  Results change if components clump differently; `clumped = false` gives the
  weights without clumping.
- `compute_Z_matrices(::MixedCanopy)` accepts wood with a reflectance spectrum
  (`spectral_coordinate`, `grid_unit`).
- `G2` and `bfG` convert the leaf density to the cosine and now agree with `G`.
- `dielectric(::LiquidSaltWater)`: the conductivity ratio uses salinity where it
  used temperature (about 0.1 % of the imaginary part above 0.4 GHz).
- `dielectric` of liquid water, sea water and moist soil: 0 °C is 273.15 K, not
  273 K (0.3 % in the conductivity of sea water, up to 0.5 % in `ε''` of pure
  water at 1.4 GHz).
- Documentation of `KuuskHotSpot`, `foursail` and `ChenLeblancClumping`: meaning
  of the hotspot sizes, origin of the clumping formula.
- Angle-based specular reflection now uses the same incidence half-angle and
  unoriented leaf-normal convention as the cosine-based API. Previously,
  negative direction dot products were folded incorrectly and downward
  normals could be evaluated outside the leaf-angle PDF. Production Z-matrix
  assembly already uses the cosine-based method.
- `foursail` no longer returns `NaN` for conservative leaves
  (`ρ + τ = 1`, e.g. `(0.5, 0.5)`). The `m → 0`, `rinf → 1`
  singularity is patched with a `cbrt(eps)` floor on `m` (same
  trick as canonical PROSAIL Fortran). The resulting answer
  matches the well-defined `ρ + τ → 1⁻` limit to ~6 decimal
  places.
- `LeafUlabyElRayes1987` now enforces its documented frequency
  domain (0.2–20 GHz) — calls outside that range throw
  `ArgumentError` instead of returning unsupported values.

### Removed (breaking)
- The unfinished `forest_prototyping/` prototype is gone, along with
  its public exports `wood_forward`, `wood_backward`, `afsal`,
  `asal`, `abs_components`. These functions referenced undefined
  module-scope names and threw `UndefVarError` on first call, so
  they had no working callers; they are removed rather than
  refactored. The Karam/Fung/Antar (1988) algorithms they sketched
  will be reintroduced as part of the planned microwave-canopy
  expansion.
- Dropped `QuadGK` and `YAML` dependencies (only `forest_prototyping`
  used them).

## v0.2.0

- Added closed-form Fourier Z matrices for bi-Lambertian canopy scattering.
- Added Stokes-aware canopy Z assembly with `npol = 1`, `3`, or `4`.
- Added additive composite canopy scattering, including diffuse + specular
  leaf components.
- Added canopy quadrature controls, clumping utilities, and a Kuusk-style
  hotspot gap-probability utility.
- Added mixed leaf/wood canopy components and wood reflectance model
  infrastructure.
- Exported the public leaf-angle distribution constructors and `G` utilities.

Specular Z matrices include Fresnel/roughness strength in the returned kernel.
Downstream RT solvers that multiply by a separate canopy single-scattering
albedo need a matching effective-albedo path before using specular components
in full layer assembly.
