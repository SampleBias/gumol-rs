# Prospective legacy semi-isotropic start-of-step scaling experiment

Test a concrete candidate on a temporary source copy of the existing
`AnisoBerendsenBarostat`: immediately before the half kick and drift, replace
its pending scale by one computed from the current saved state's uncorrected
stress, using the existing reference-linear semi-isotropic formula. Retain the
rest of the implementation, including the position and velocity constraints,
and do not apply this patch to the application. The original implementation
is a control. Neither version includes constraint virial in its feedback.

Use the previously published moving SETTLE water plus Lennard-Jones probe
fixture. It is reused, not a held-out system. Produce fresh reference
trajectories with pinned double-precision GROMACS 2024.5 at 1 and 2 fs, for
10 steps. Use velocity Verlet, semi-isotropic Berendsen coupling, 100/100 bar,
0.003 bar^-1, 1.3 ps coupling time, and no thermostat, center-of-mass removal,
or dispersion correction. These are diagnostic settings, not production ones.
Save every step, run on one CPU thread, verify processed settings, expected
warnings, constraint algorithm, binary and library hashes, and all inputs.

Compare both Gumol versions with the reference at matching steps 0 through 10:
each position and box length within 1e-6 nm, each velocity within 1e-4 nm/ps,
and each physical force within 1e-5 kJ/mol/nm. Report the GROMACS absolute
pressure tensor and the Gumol uncorrected saved-state stress as a diagnostic,
not as equivalent quantities or a passing criterion: the legacy integrator
omits the constraint virial and evaluates feedback at a different stage.
Require finite values, correct timestamps and dimensions, initial fixture
agreement, nonzero velocity and force, nontrivial cell scaling, and actual
constraint impulses. Report baseline and candidate separately and preserve
every failure. The numerical limits are the previous synchronized-water
investigation's limits; they are not to be adjusted after inspecting results.

A pass would support only this one deterministic, short, reused synthetic
case; it would not validate pressure, production barostats, the thermostat,
membranes, study systems, or the completed application. A failure does not
isolate a unique cause. Reviewer selection remains deferred.
