# Coupled hydrogen branch: pressure and saved geometry

**The targeted pressure and trajectory comparisons passed; the saved
constraint geometry remains a problem.** The [protocol](HYDROGEN_BRANCH_GMX_PRESSURE_PROTOCOL.md)
compared the actual experimental synchronized Gumol barostat with
double-precision GROMACS 2024.5 on a synthetic interacting five-atom system.
It used three coupled C–H constraints, two orthorhombic cells, 1 and 2 fs
steps, and 100 steps per case, with positions, velocities, forces, cell and
absolute pressure sampled every ten steps. There was no thermostat.

All four cases passed the comparison limits after a
[processed-settings audit](HYDROGEN_BRANCH_GMX_SETTINGS_AUDIT_PROTOCOL.md).
The largest differences in that audit were 3.56e-8 nm position, 7.84e-9
nm/ps velocity, 1.54e-6 kJ/mol/nm force, 3.67e-8 nm cell length and 8.86e-5
bar pressure, against limits of 1e-6 nm, 1e-4 nm/ps, 1e-5 kJ/mol/nm,
1e-6 nm and 0.005 bar respectively. Recorded cell scales agreed with actual
Gumol cell changes; all cases had nonzero physical force, motion, constraint
virial and cell scaling. The [audit report](hydrogen-branch-gmx-settings.json)
records settings, preprocessing warnings, case maxima, checkpoints, source and
reference binary/library hashes.

Both engines' sampled postscale bond lengths showed similar errors. The
maximum was 9.20e-6 nm at 1 fs and 1.85e-5 nm at 2 fs. At 2 fs this is
about 1.69e-4 relative to the 0.109 nm target, exceeding Gumol's existing
1e-4 relative position-monitor threshold. The existing monitor ran before
scaling, so this comparison does not establish acceptable saved geometry.
The diagnostic pressure coupling is not an NPT ensemble validation;
GROMACS also reported its expected Berendsen and COM-removal warnings.

## Opt-in saved-state monitor

The [monitor protocol](SAVED_CONSTRAINT_MONITOR_PROTOCOL.md) adds an explicit
`with_saved_constraint_monitor()` option to the experimental synchronized
barostat. It applies the existing position-monitor tolerance after cell and
coordinate scaling, without adding a projection or altering the default
dynamics. If it fails, the step is invalidated; it can already have modified
the system and does not roll it back. Unit tests covered an in-tolerance 1 fs
dimer, an over-tolerance 2 fs dimer, the default-off 2 fs case and error
invalidation.

The [post-change comparison](hydrogen-branch-gmx-after-monitor.json), with the
monitor left off, repeated and passed all four cases against GROMACS; the
largest pressure difference was 8.86e-5 bar and the largest saved bond error
remained 1.85e-5 nm. Source snapshots corresponding to the pre-monitor audit
are preserved in [constraints](constraints-before-saved-monitor.rs.txt) and
[synchronized barostat](synchronized-before-saved-monitor.rs.txt); their
hashes match that report. This is evidence that the guard detects the issue,
not that it fixes constrained pressure or geometry.

## Reference setup and limits

The first comparison stopped during GROMACS preprocessing because the
archived reference lacked `residuetypes.dat`; the [failure](hydrogen-branch-gmx-pressure.json)
is preserved. The [runtime follow-up](HYDROGEN_BRANCH_GMX_RUNTIME_FOLLOWUP.md)
used a documented two-entry synthetic residue classification file. Its
[numerical result](hydrogen-branch-gmx-runtime.json) passed but checked only a
subset of processed settings, motivating the full audit above. No original
failure was replaced.

Verification included the three pressure-harness unit tests, the monitor unit
test, `cargo test --offline -p gumol-sim --lib` (257 passed, one ignored),
and `cargo fmt --check`. This result does not validate the legacy barostat,
postscale impulse convention, thermostat integration, longer ensemble
sampling, full force-field import, GPU, POPC/WALP23 or study production.
