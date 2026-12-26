# Style of the canopy packages

Approved for all canopy packages, 26 December 2026.

For LeafPhotosynthesis, CanopyOptics, CanopyRadiation, CanopyColumn and the composable canopy. Code should read as if one author had written it. The base is LeafPhotosynthesis and CliMA's DeveloperGuides; where they differ, the reason for the choice is given. **[F]** the formatter does it, **[T]** a test or search finds it, **[R]** a reviewer checks it.

## Names

1. Types `TitleCase`; functions, variables, fields, keywords `snake_case`; constants `UPPER_CASE`. [T]
2. What a caller types (types, functions, fields, keywords) is ASCII and a full word. Allowed short forms: the table and `par nir sif gpp co2 lai sai pai vpd`. [T]
3. Greek letters and one-letter symbols only inside a function, and only the usual symbol of the formula in the docstring. Use `ε` and `ϕ`, not the look-alikes `ϵ` and `φ`. [T]
4. Same quantity, same name, same unit: the table. Another unit is part of the name (`pressure_hpa`). A place is a prefix (`leaf_`, `ground_`), for temperature and humidity a suffix (`T_leaf`, `q_air`). [R]
5. Number type `FT`; never `T`, which is temperature. Other type parameters: one capital letter of what they stand for. [T]
6. Abstract types start with `Abstract`: so do 44 of 45 in our three older packages and 57 of 59 in ClimaLand; the CliMA guide prefers the bare name. [T]
7. No leading underscore in new and rewritten files. What `export` and `public` do not list is private. [T]

| Quantity | In formulas | In code | Unit |
|---|---|---|---|
| Temperature of leaf, air, ground surface | T_l, T_a, T_g | `T_leaf`, `T_air`, `T_ground` | K |
| Specific humidity | q | `q_air` | kg kg⁻¹ |
| Mixing ratio of vapour | r | `r_air` | kg kg⁻¹ dry air |
| Vapour pressure deficit | D | `vpd` | Pa |
| Air pressure | P | `pressure` | Pa |
| CO₂ in air | χ | `co2` | mol mol⁻¹ dry air |
| CO₂ partial pressure at the leaf | C_a, C_s, C_i | `ambient_co2`, `surface_co2`, `intercellular_co2` | Pa |
| Wind speed | u | `wind` | m s⁻¹ |
| Friction velocity | u★ | `friction_velocity` | m s⁻¹ |
| Leaf, stem, plant area index | L, S, P | `lai`, `sai`, `pai` | m² m⁻² |
| Leaf area index above a height | L(z) | `lai_above` | m² m⁻² |
| Height of canopy; of one plant | h | `canopy_height`; `height` | m |
| Height of the forcing above the canopy top | z_ref | `reference_height` | m |
| Thickness of a layer; time step | Δz; Δt | `dz`; `dt` | m; s |
| Number of layers | N | `n_layers` | 1 |
| Clumping index | Ω | `clumping` | 1 |
| Cosine of the solar zenith angle | μ | `cos_zenith` | 1 |
| Leaf reflectance, transmittance, emissivity | ρ, τ, ε | `reflectance`, `transmittance`, `emissivity` | 1 |
| Absorbed light; its heat | – | `absorbed_par`; `absorbed_shortwave` | mol m⁻² s⁻¹; W m⁻² |
| Stomatal conductance, water vapour | g_s | `stomatal_conductance` | mol m⁻² s⁻¹ |
| Its lowest value; slope of the law | g₀; g₁ | `minimum_conductance`; `stomatal_slope` | mol m⁻² s⁻¹; by law |
| Leaf boundary layer conductance | g_bh, g_bw, g_bc | `boundary_conductance_heat`, `…_water`, `…_co2` | mol m⁻² s⁻¹ |
| Capacities at 25 °C | V, J | `vcmax25`, `jmax25` | mol m⁻² s⁻¹ |
| Net assimilation, leaf respiration, transpiration | A_n, R_d, E | `net_assimilation`, `respiration`, `transpiration` | mol m⁻² s⁻¹ |
| Sensible, latent heat; positive upwards | H, λE | `sensible_heat`, `latent_heat` | W m⁻² |
| Water potential of leaf, soil | ψ_l, ψ_s | `leaf_water_potential`, `soil_water_potential` | Pa |

LeafPhotosynthesis computes in µmol m⁻² s⁻¹; its docstrings say so, and only CanopyColumn's connection to it converts.

## Functions and types

8. Argument order: what is overwritten; the model or law; state; forcing; numbers; `dt`. Constructors start with `toml_dict` or `FT`. A function that writes an argument ends in `!` and returns `nothing`. [R]
9. At most 7 positional arguments in a public function; group more in a struct or `NamedTuple`. Keywords for constructors and user calls, not inside a column kernel. [T]
10. Choices are types with methods, never `Symbol`, `String`, `Bool` flags or `isa`. A variant is one struct plus the methods that the docstring of the abstract type lists. [R]
11. Structs are immutable and hold concrete fields. Values are `FT <: Real` where derivatives go through them, else `FT <: AbstractFloat`. Methods do not bind `FT` across arguments: take it from a value. [R]
12. Physical and tuning values come from TOML through typed structs; `2`, `1 / 2`, `zero(x)` are written plainly. [T]
13. Short form `f(x) = …` for one expression, else `function … return … end`, always with `return`. One statement per line. No nested `? :`. [R]
14. Wrong input: `ArgumentError` or `DimensionMismatch` in the constructor or at the entry, one sentence with name and limit. No `@assert` in `src`. Kernels return `NaN` or a status and never throw. [T]
15. `@inline` for functions of a column kernel; `@inbounds` only with a measured gain. [R]

## Docstrings and comments

16. Every public name, and every function used in another file, has this docstring; other functions one line (CanopyColumn's `test_docstrings.jl` finds missing ones). Functions start with a verb ("Return", "Compute", "Fill"), types with a noun. [T/R]

```julia
"""
    ground_wind(law, wind, pai) -> wind

Return the wind speed [m s⁻¹] that drives the exchange of the ground below the plant area `pai`.

# Arguments
- `law`: an [`AbstractGroundPathLaw`](@ref).
- `wind`: wind speed at the canopy top [m s⁻¹].
"""
```

17. Units in square brackets with exponents: `[W m⁻²]`, `[1]` without dimension; per leaf or ground area where unclear: `[mol m⁻² leaf s⁻¹]`. (CliMA's guide writes `[W/m²]`; two or more divisions are ambiguous.) [T]
18. Struct fields: a string with unit above each field and `$(DocStringExtensions.FIELDS)` under `# Fields`, as in ClimaLand. LeafPhotosynthesis has no dependencies and lists its fields in the text. [T]
19. A comment gives a reason or a limit that the code cannot show, true today; no history, plan steps or names of reviews. [R]

## Files, layout, tests

20. One process per file, at most about 500 lines, beginning with one to three comment lines on what it contains. No banners (`#####`, `# ----`): a file that needs them is split. [T]
21. Order: types, constructors, interface, methods, helpers. `export` and `public` stand together at the top of the module file. [R]
22. The shared `.JuliaFormatter.toml`, version 2.10.1; lines up to 100 characters also in comments and docstrings, which the formatter leaves alone. (CliMA uses 80 to 92; full words need the room.) No alignment with extra spaces except in matrices. [F/T]
23. Tests mirror `src`: `test/<part>.jl`. One `@testset` per principle, named by a sentence that states it ("Two half plants act as one"). Both precisions in a loop; tolerances named, with their reason; `@inferred` and zero allocations for kernels. Aqua and ExplicitImports run in each package. [R]
