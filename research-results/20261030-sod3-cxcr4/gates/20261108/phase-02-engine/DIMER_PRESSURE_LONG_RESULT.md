# Independent dimer impulse reconstruction over longer trajectories

**Result: the targeted checks passed for both new geometries at 1 and 2 fs.**
For each case, the existing synchronized experimental sequence and pinned
double-precision GROMACS 2024.5 ran 1,000 steps: 1 ps at 1 fs or 2 ps at
2 fs. The [protocol](DIMER_PRESSURE_LONG_PROTOCOL.md) specified interacting
constrained dimers in two three-dimensional arrangements and orthorhombic
cells. Coordinates, velocities, forces, cell and pressure were compared at
101 matching timestamps, every ten steps, including both endpoints.

The reconstruction used GROMACS positions, velocities and cell values. A
separate NumPy calculation evaluated the Lennard-Jones force and physical
virial, formed the next unscaled trial drift and solved each dimer's scalar
mass-weighted bond projection independently. It then added twice the resulting
position-impulse virial to the kinetic and physical terms at the saved volume.
This is an independent algebraic calculation **using the reference trajectory**;
it is not a separate long-time simulation or a direct measurement of an
isolated constraint-pressure component in GROMACS.

All 7,878 component checks passed per case. The largest differences across the
four cases were:

| Comparison | Maximum component error | Limit |
| --- | ---: | ---: |
| Gumol/GROMACS position | `2.22e-7 nm` | `1e-6 nm` |
| Gumol/GROMACS cell length | `2.10e-7 nm` | `1e-6 nm` |
| Gumol/GROMACS force | `4.68e-6 kJ/mol/nm` | `1e-5 kJ/mol/nm` |
| Gumol/GROMACS absolute pressure | `8.08e-5 bar` | `0.005 bar` |
| Analytic force/GROMACS force | `5.58e-12 kJ/mol/nm` | `1e-5 kJ/mol/nm` |
| Independent/Gumol impulse virial | `2.81e-7 kJ/mol` | `0.002 kJ/mol` |
| Reconstructed/GROMACS pressure | `8.05e-5 bar` | `0.005 bar` |

The maximum reconstructed constraint-pressure contribution was between
`0.418` and `0.672 bar` across cases. Omitting it produced a maximum
reconstructed pressure error between `0.418` and `0.672 bar`; this is a
negative control on the reconstructed total pressure, not a standalone
GROMACS decomposition. All velocity checks also passed. The first observed
crossings of each selected x/y boundary occurred in the same sampled frame
in both engines: step 20 at 1 fs and step 10 at 2 fs. Sampling and cadence
checks do not rule out unsampled excursions.

The [machine record](dimer-pressure-long-reference.json) contains per-case
maxima and check counts, the strongest impulse sample, crossing observations,
commands and hashes. The [first passing comparison](dimer-pressure-long-first-comparison.json)
and its [exact validator](dimer-pressure-long-first-validator.py.txt) are
retained. After the first pass, the harness added explicit nonzero cell-scale
sensitivity guards and repeated the experiment; the reference limits and
physical settings were unchanged. Raw trajectories and logs are held only in
temporary storage.

These are short deterministic synthetic tests, not production-ensemble
validation. They do not resolve the existing legacy-barostat mismatch, the
earlier 2 fs CSVR ensemble failure, POPC or WALP23 behavior, actual study
systems or independent validation of the completed application. Reviewer
selection remains deferred.
