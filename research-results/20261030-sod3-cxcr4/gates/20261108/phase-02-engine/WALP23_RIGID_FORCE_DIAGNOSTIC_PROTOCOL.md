# Diagnose the rigid-water cleanup force screen

Both corrected cleanup attempts reduced energy and met the geometry checks but
missed the 2,500 kJ/mol/nm maximum **unprojected** force screen. Run a
separate 25-iteration diagnostic from the same coordinates with the same
force field, restraints, explicit rigid-water constraints and PME settings.
Record the largest raw force and its atom identity, force-component RMS, and
a mass-weighted tangent-projected force: set temporary velocities equal to
force divided by mass, project those velocities with OpenMM's constraint
solver, and multiply by mass again. Record the largest projected force and its
atom identity and RMS. Require finite values, all 24,867 constraints and an
energy decrease; do not treat any particular projected-force value as a
pre-established acceptance limit or as OpenMM minimizer convergence. Retain
the result, resource use and failures. Use one CPU thread, a 4 GiB virtual
address-space bound and a 180-second wall limit.

This isolates whether constraint-normal forces contribute to the observed
maximum; it cannot by itself validate the membrane preparation, its
equilibration, the pressure route or an ensemble.
