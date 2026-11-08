# Moving force-driven constraints and scaled-cell pressure

**Result: targeted trace and paired pressure-difference checks pass; the full
barostat pressure convention remains open.**

The [trace protocol](SCALED_FORCE_IMPULSE_PROTOCOL.md) compares the existing
Gumol semi-isotropic diagnostic with an independent dense calculation of three
steps for a reused moving SETTLE water interacting with an LJ particle. All
654 recorded component checks pass across 1 and 2 fs. The largest errors
were `2.40e-11 Å` for position, `1.12e-12 Å/fs` for final velocity,
`1.09e-7 bar` for the uncorrected feedback tensor and `2.82e-7 kJ/mol` for
either constraint-impulse virial. The negative control detects an omitted
physical force. The full [trace result](scaled-force-impulses-reference.json)
contains all stages, commands, source and executable hashes. This verifies the
observed legacy feedback and impulses, not their physical combination.
The trace was rerun after adding the synchronized prototype; its
[pre-prototype record](scaled-force-impulses-pre-sync.json) is retained.

The [paired pressure protocol](SCALED_FORCE_PRESSURE_PROTOCOL.md) compares
pressure-on and pressure-off GROMACS runs of that moving force-driven fixture.
Twice the independently reconstructed scaling-projection virial divided by
volume predicts their first-step pressure difference to within `0.00121` and
`0.00195 bar` at 1 and 2 fs, below the predeclared `0.005 bar` component
limit. All 56 checks pass; the [machine result](scaled-force-pressure-reference.json)
records the original tensors and pressure differences. The hypothesis was
selected from earlier observations and is only about this paired difference.

The [held-out protocol](SCALED_FORCE_HELDOUT_PROTOCOL.md) then changes the
geometry, velocities, targets, coupling and runs three steps. The saved
pressure-on coordinates were inverse-scaled and verified against the rigid
geometry before independently projecting them. Across all nine components,
the largest error in predicted pressure-on minus pressure-off was `0.00198 bar`
at 1 fs and `0.00337 bar` at 2 fs, within the same `0.005 bar` bound. The
error increased over the three steps in this fixture. All 100 checks in the
[repeated result](scaled-force-heldout-reference.json) pass. The
[initial record](scaled-force-heldout-initial.json) and exact matching
[initial validator](scaled-force-heldout-initial-validator.py.txt) are
preserved; the repeat added an explicit initial coordinate and box identity
check without changing settings or limits.

These are comparisons **between paired GROMACS trajectories**, with the
scaling-impulse prediction calculated offline. The held-out test does not run
Gumol and does not measure the absolute constraint pressure or prove that
forces, kinetic stress and constraint terms have compatible time levels in a
Gumol barostat. The original matched-time Gumol/GROMACS failure is unchanged.
Berendsen's ensemble warning was allowed only for these diagnostic runs.
No new pressure feedback has been connected. A prospective cross-engine
test of the complete pressure and integration sequence, followed by thermostat
and membrane checks, is still required before treating it as production-ready.
