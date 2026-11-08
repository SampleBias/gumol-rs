# Experimental synchronized barostat with deterministic thermostat

Extend the Rust-only synchronized prototype with an explicitly selected
Berendsen velocity-rescaling thermostat for diagnostic use. At the saved
full-step state, evaluate kinetic and physical-force stress. Apply the
thermostat once to the velocities, then perform the existing half kick, drift,
position projection, candidate constraint-pressure calculation and cell
scaling; complete the following velocity half kick and velocity projection.
The original unthermostatted method and all defaults must stay unchanged.
Reject unsupported temperature overrides, changed state and non-finite
thermostat results. This coupling is experimental, not a production ensemble.

Use the existing moving SETTLE/LJ fixture and the same 100-step settings as
the [water protocol](SYNC_LONG_WATER_PROTOCOL.md), adding one System
temperature group, a 300 K Berendsen target, 0.5 ps coupling time and coupling
every step. Gumol's coupling time is expressed in integration steps. Compare
with pinned double-precision GROMACS 2024.5 `md-vv`, SETTLE and matching
Berendsen temperature and pressure coupling at 1 and 2 fs. Keep center-of-mass
removal and dispersion correction disabled. Permit only the predeclared
Berendsen-barostat and disabled-center-of-mass-removal reference warnings; any
other warning is a setup failure, not evidence of a pass.

At steps 0, 10, ..., 100 require the same component limits as the water
protocol: `1e-5 Å` for box lengths and positions, `1e-6 Å/fs` for velocities,
`1e-5 kJ/mol/nm` for forces and `0.005 bar` for absolute pressure. Check
finite data, time and fixture identity, scales, nonzero forces and actual
constraint impulses. Confirm the thermostat changes at least one saved
velocity component relative to the corresponding prior thermostat-off
reference by more than `1e-5 nm/ps`. Preserve all failures, setup warnings,
versions and input/source hashes; do not change thresholds after observation.

This deterministic thermostat is a controlled time-ordering diagnostic. A
pass does not establish canonical sampling, a validated production thermostat,
pressure coupling for a membrane, study models or independent validation of
the completed application.
