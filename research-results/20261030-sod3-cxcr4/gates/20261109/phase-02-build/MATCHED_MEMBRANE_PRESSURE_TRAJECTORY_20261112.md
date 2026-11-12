# Independently propagated membrane pressure trajectories

**Status: bounded comparison screens passed.** The
[prospective protocol](matched-membrane-pressure-trajectory-v1.json) uses the
fresh POPC and WALP starting frames from the
[preceding pressure check](FRESH_MEMBRANE_PRESSURE_20261112.md). Each native
trajectory runs eight 1 fs constrained steps with a semi-isotropic molecular
Metropolis trial per step. An independent OpenMM Reference trajectory starts
from the same post-setup positions and velocities, advances its own dynamics,
and makes its own volume-move decisions using the native-recorded volume
increments, proposal axes and acceptance variates.

The reference also uses the native-recorded CSVR velocity multiplier at each
step. It therefore tests independent integration and pressure-move decisions
under a shared thermostat schedule; it does not independently test the CSVR
random generator or the thermostat's response to a different kinetic energy.
The OpenMM reference uses the same converted POPC parameter ingredient, with
WALP assembled separately using the peptide XML and atom map.

Both native trajectories completed all eight steps, each with seven accepted
and one rejected proposal and all constraint checks passing. Their recording
wrapper reproduced the earlier conditional control's decisions; maximum
native position differences relative to that earlier run were `5.78e-12 nm`
for POPC and `8.55e-12 nm` for WALP, an exploratory consistency observation.
The native capture manifest SHA-256 is
`5bbd566d148e9f93533bea658905d31a786c34d2fc8a269fbe7971d731bf38fd`.

The comparisons use the previous `1e-4 nm` position and `0.01 nm/ps`
velocity screens, a `1e-8 nm` cell screen, the earlier conditional
energy/cost limits, and independent constraint checks. Initial forces are
checked at the same coordinates on two reference meshes. The earlier
unadjusted pressure failures remain recorded. Eight steps cannot establish
NPT ensemble sampling, membrane equilibration, long-time stability, GPU
correctness, or Phase 2 acceptance.

| System | Steps and decisions matching | Maximum position-component difference | Maximum velocity-component difference | Maximum cell-length difference |
| --- | --- | ---: | ---: | ---: |
| POPC | 8 of 8 | `2.50e-8 nm` | `6.53e-6 nm/ps` | `2.67e-15 nm` |
| WALP23/POPC | 8 of 8 | `2.85e-8 nm` | `7.13e-6 nm/ps` | `2.67e-15 nm` |

All 16 step screens passed, including force agreement and mesh convergence at
the shared initial states, independent decisions, proposed energy-change and
cost limits, and constraint geometry in both trajectories. The largest
reference constraint error was `2.93e-8` relative to its target. Across both
systems, the maximum proposed energy-change difference was
`0.000179 kJ/mol` and maximum acceptance-cost difference was `0.0000710`,
below the `0.001` cost limit. The normal trial was rejected and the lateral
trials accepted in these captures, so accepted normal moves and rejected
lateral moves are not covered here.

The independent reference manifest SHA-256 is
`99e6d08fe52e41aae3f2a1570c90161e20e2b2f1c029263b6e3477b1cc4be99a`.
All 28 recorded native and reference output hashes matched. A preliminary
POPC reference propagation was performed while the WALP native capture ran;
the table reports the subsequent separately recorded final comparison.
