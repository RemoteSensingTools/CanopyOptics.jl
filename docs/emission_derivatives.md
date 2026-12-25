# Leaf emission first derivatives

Regular-plate and two-zone dorsiventral photon fates now accept Float32/Float64
ForwardDiff inputs on CPU. The existing escape and birth-profile types remain the
interface. Mixed active/primal inputs with the same base precision are promoted;
mixing Float32 and Float64 is rejected. Typed constructors retain their original
same-scalar contract. No additional dependency or spectral/yield convention is
introduced.

The effective exponential birth-depth and escape approximations are unchanged.
`front`, `back` and `reabsorbed` remain probabilities per internally produced
photon, summed over hemispheric faces. They do not specify a viewing-direction
radiance. The two-zone model preserves anatomical adaxial-to-abaxial orientation
and terminal reabsorption.

Numerical limits require more than changing type constraints. The depth integral
uses its Taylor continuation near zero so its derivative remains −1/2. Signed
overlaps retain separate excitation/emission-depth partials when the two depths
are equal. Restricting the zero-emission-depth constant shortcut to primal values
preserves both the exact lossless primal result and the active first absorption
slope. Domain checks inspect primal values so valid boundary
points are not rejected based on the arbitrary AD seed sign.

Zero depth and unit transmission are interpreted through their feasible
one-sided physical limits. An inactive zone with no specified birth profile cannot
be differentiated into an active one; supply a defined profile first. Very small
trapping probabilities may have enormous or unrepresentable derivatives even
when primal probabilities are representable. Validation claims cover ordinary,
well-conditioned first derivatives, not every extreme tangent or second derivatives.

`diffuse_plate_optics` and `dorsiventral_plate_optics` preserve active material
depths, refractive indices and surface parameters through preparation. The latter
also promotes active surface-index keywords and the scalar types of replaceable
surface models. Existing PROSPECT attenuation and surface-interface kernels own
that physics. The zero-material-depth PROSPECT first derivative is valid; its
second derivative is singular. Preparation remains a host operation.

The test oracle independently integrates photon birth density and solves a
boundary-arrival balance (two states for the regular plate, four for the two-zone
plate). Its Jacobian and primal finite differences check individual fates, not
only their sum. Tests include equal/zero depths, normalization ties, numerical
formula switches, anatomical reversal, the matched-zone slab limit and prepared
optical sensitivities. Existing primal/extreme-value and allocation tests remain
part of the regression gate. This stage does not validate GPU derivatives,
end-to-end pigment inversion or a full leaf-spectrum fit.
