# Interacting constrained dimers crossing periodic boundaries

Compare two moving C–H dimers with one another under the synchronized
experimental pressure sequence and pinned double-precision GROMACS 2024.5.
Each C has mass 12 u, H has mass 1 u and each C–H distance is constrained to
0.1 nm. The only nonzero physical interaction is C–C Lennard-Jones with
sigma 0.3 nm, epsilon 0.4 kJ/mol and cutoff 0.8 nm; the two C atoms belong to
different molecules. Use a 3 nm cube and these wrapped coordinates in nm:

| Atom | Position | Velocity (nm/ps) |
| --- | --- | --- |
| C1 | (2.995, 2.700, 1.500) | (0.180, 0.010, 0.000) |
| H1 | (0.055, 2.780, 1.500) | (0.148, 0.034, 0.000) |
| C2 | (0.340, 2.995, 1.500) | (0.000, 0.180, 0.000) |
| H2 | (0.400, 0.075, 1.500) | (-0.032, 0.204, 0.000) |

Each dimer initially straddles a periodic boundary. Require C1 to cross x
and C2 to cross y during the run, established independently from the recorded
fractional-coordinate series in each engine. Require nonzero pair forces,
constraint impulses and cell scaling. Use 100 steps at 1 and 2 fs, no
thermostat, semi-isotropic Berendsen targets 110/90 bar, compressibility
`0.003 bar⁻¹`, 1.3 ps coupling time and every-step coupling. No center-of-mass
removal or dispersion correction is used. These are deliberately diagnostic
settings, not a production ensemble.

Compare the 21 matched timestamps at steps 0, 5, ..., 100. For positions,
compare nearest periodic images in the reference cell, without changing atom
order; compare velocities, forces, box lengths and all nine absolute pressure
components directly. Require per-component errors no larger than `1e-5 Å`
for positions and box lengths, `1e-6 Å/fs` for velocities, `1e-5 kJ/mol/nm`
for forces and `0.005 bar` for pressure. Validate all 101 Gumol states, the
recorded scales, reference timestamps and orthorhombic cells, initial fixture
identity and both crossings. GROMACS must report modular velocity-Verlet and
LINCS. Allow exactly its known Berendsen-barostat and disabled-center-of-mass
warnings, documenting them as diagnostic-only. Preserve all results, failures,
source and binary hashes; do not adjust thresholds after observation.

This small synthetic case tests multiple constraint groups and boundary
crossings, not thermostat sampling, membranes, the study systems, or the
finished application's independent validation.
