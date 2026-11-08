# Prospective interacting-dimer CSVR comparison

Repeat the earlier five-seed constrained-CSVR investigation on the same
boundary-crossing dimers, now with C–C Lennard-Jones interactions across the
molecules: sigma 0.3 nm, epsilon 0.4 kJ/mol, cutoff 0.8 nm and energy shifted
to zero at the cutoff. H atoms have zero nonbonded interaction; charges and
dispersion correction are zero. Use the previously specified masses, bonds,
velocity-Verlet step, LINCS/SHAKE/RATTLE constraints, thermostat, temperature,
seeds, equilibration, frame count and comparison metrics, tolerances and
pinned GROMACS build from CSVR_MULTISEED_GROMACS_PROTOCOL.md. Use a 0.9 nm
Verlet list and explicitly fixed buffer in GROMACS, with potential-shift; Gumol
uses shifted LJ and updates its neighbor list each step.

Require finite kinetic and potential energies, ten kinetic degrees of freedom,
all sampled bond lengths in the existing diagnostic tolerance, and nonzero
LJ potential in at least one percent of post-equilibration samples in each
engine pooled across replicas. Check GROMACS kinetic and LJ energy labels and
times, processed settings and the expected disabled-COM warning. Apply the
same previously specified kinetic mean, variance and CDF limits to each engine
and to their differences. Record results, failures, limits, warnings, exact
source, binary and input hashes and per-replica summaries. Do not change limits
after observing data.

This is an interacting, fixed-cell kinetic-energy marginal test, not a direct
frame-wise comparison of stochastic trajectories, a sampled coordinate
ensemble, variable-cell thermostat validation, membrane validation, or final
independent application validation. Samples are correlated and five seeds do
not prove statistical independence.
