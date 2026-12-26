"""
    plate_excitation(escape, entry_front, entry_back, incident_front, incident_back)

Solve passive excitation in a regular plate or two-zone plate with the geometry
of `escape`, prepared at the EXCITATION wavelength. Entry probabilities must match
the caller's surface convention. Incident/outgoing/absorbed values share photon
units and area basis. Return `outgoing_front`, `outgoing_back`, per-zone `absorbed`,
and raw zone `forward`/`backward` intensities for exponential birth preparation.

No pigment, antenna selection, fluorescence yield, spectral table or canopy is
chosen. Partition absorption within each homogeneous zone separately; birth weights
for fluorescence must use selected antenna photons, not all material absorption.
Zero incident amplitude retains its derivative. An unresolved nearly trapping
cavity throws DomainError. Same-base Float32/64 Dual inputs are supported on CPU.
"""
function plate_excitation end

function _excitation_inputs(escape_values, entry_front, entry_back, incident_front, incident_back)
    v=_emission_promote(
        plate_excitation, escape_values..., entry_front, entry_back, incident_front, incident_back,
    )
    all(
        x -> isfinite(prospect_primal(x)) && 0 <= prospect_primal(x) <= 1,
        (entry_front, entry_back),
    ) ||
        throw(ArgumentError("Entry probabilities must lie in [0,1]"))
    all(
        x -> isfinite(prospect_primal(x)) && prospect_primal(x) >= 0,
        (incident_front, incident_back),
    ) ||
        throw(ArgumentError("Incident photons must be finite and nonnegative"))
    v
end

function _excitation_cavity_check(det, scale)
    base=_leaf_base_float(typeof(det))
    isfinite(prospect_primal(det)) && prospect_primal(det) > 16eps(base)*prospect_primal(scale) ||
        throw(DomainError(det, "Unresolved nearly trapping excitation cavity"))
end

function plate_excitation(escape::RegularPlateEscape, entry_front::_EmissionScalar,
    entry_back::_EmissionScalar, incident_front::_EmissionScalar, incident_back::_EmissionScalar)
    a, t, ef, eb, qf, qb=_excitation_inputs((escape.emission_depth, escape.interface_transmission),
        entry_front, entry_back, incident_front, incident_back)
    tau=exp(-a)
    loss=-expm1(-a)
    r=one(t)-t
    v=r*tau
    det=(t+r*loss)*(one(v)+v)
    _excitation_cavity_check(det, one(det)+v*v)
    F=(ef*qf+v*eb*qb)/det
    G=eb*qb+v*F
    absorbed=((F+G)*loss,)
    outgoing_front=(one(ef)-ef)*qf+t*tau*G
    outgoing_back=(one(eb)-eb)*qb+t*tau*F
    all(isfinite, (F, G, outgoing_front, outgoing_back, absorbed...)) ||
        throw(DomainError(a, "Nonfinite excitation solution"))
    (; outgoing_front, outgoing_back, absorbed, forward = (F,), backward = (G,))
end

function plate_excitation(escape::DorsiventralPlateEscape, entry_front::_EmissionScalar,
    entry_back::_EmissionScalar, incident_front::_EmissionScalar, incident_back::_EmissionScalar)
    a1, a2, t1, t2, ti, ef, eb, qf, qb=_excitation_inputs(
        (escape.adaxial_depth, escape.abaxial_depth,
            escape.adaxial_transmission, escape.abaxial_transmission, escape.interface_transmission,
        ),
        entry_front, entry_back, incident_front, incident_back)
    tau1=exp(-a1)
    tau2=exp(-a2)
    l1=-expm1(-a1)
    l2=-expm1(-a2)
    r1=one(t1)-t1
    r2=one(t2)-t2
    ri=one(ti)-ti
    R1=r1*tau1*tau1
    R2=r2*tau2*tau2
    T1=t1+r1*l1*(one(tau1)+tau1)
    T2=t2+r2*l2*(one(tau2)+tau2)
    d1=ti+ri*T1
    d2=ti+ri*T2
    c1=ti*R1
    c2=ti*R2
    det=T1*T2+ti*(T1*R2+T2*R1)
    _excitation_cavity_check(det, d1*d2+c1*c2)
    H1=(ef*qf*tau1*d2+c1*eb*qb*tau2)/det
    H2=(d1*eb*qb*tau2+c2*ef*qf*tau1)/det
    G1=ri*H1+ti*H2
    F1=ef*qf+r1*tau1*G1
    F2=ti*H1+ri*H2
    G2=eb*qb+r2*tau2*F2
    absorbed=((F1+G1)*l1, (F2+G2)*l2)
    outgoing_front=(one(ef)-ef)*qf+t1*tau1*G1
    outgoing_back=(one(eb)-eb)*qb+t2*tau2*F2
    all(isfinite, (F1, G1, F2, G2, outgoing_front, outgoing_back, absorbed...)) ||
        throw(DomainError(det, "Nonfinite excitation solution"))
    (; outgoing_front, outgoing_back, absorbed, forward = (F1, F2), backward = (G1, G2))
end
