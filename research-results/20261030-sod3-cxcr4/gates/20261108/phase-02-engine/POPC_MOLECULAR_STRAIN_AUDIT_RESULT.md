# Cropped POPC molecular-strain cutoff audit

**The audit completed, and cutoff crossings constrain the pressure-reference
calculation.** It examined molecular-centroid strain on three related,
post-constraint cropped POPC/water states, following the
[protocol](POPC_MOLECULAR_STRAIN_AUDIT_PROTOCOL.md). Connected groups were
independently reconstructed from the Amber topology, with 1,273 molecules
matching each regenerated Gumol state.

| Strain magnitude | Active crossings across the three axes and states |
| --- | ---: |
| 1e-5 | 27–42 per axis/state |
| 1e-6 | 1–6 per axis/state |
| 1e-7 | 0–1 per axis/state |
| 1e-8 | 0 per axis/state |

The [machine record](popc-molecular-strain-audit.json) lists each axis,
crossing examples, controls, hashes and resource measurements. One active
pair in seed 13079 was only 9.28e-10 nm from the cutoff before strain.
Synthetic positive/negative controls and 99–144 scalar/vector crossing
checks passed per state. A zero count compares the two strained endpoints;
it does not by itself exclude a double crossing between them or establish
that finite-difference energy and pressure are numerically converged.

The result does not validate PME virial, molecular pressure, force-field
conversion, membrane preparation or an ensemble. The three configurations
remain related perturbations of one cropped system, and the earlier
[atomic-strain audit](popc-strain-cutoff-audit.json) remains unchanged.
