# Prospective combined constrained CSVR and variable-cell comparison

Compare the experimental Gumol synchronized pressure/CSVR sequence with
pinned double-precision GROMACS 2024.5 velocity Verlet, LINCS, v-rescale and
semi-isotropic Berendsen coupling. Use the existing two interacting C–H dimer
boundary-crossing fixture and Lennard-Jones topology, 10 degrees of freedom,
no COM removal or dispersion correction, a 3 nm initial box, 300 K target,
0.5 ps thermostat relaxation, 1.3 ps pressure relaxation, 0.003 bar^-1
compressibility and 110/90 bar lateral/normal targets. These deliberately
strong pressure settings are diagnostic, not membrane parameters. For each
of 1 fs and 2 fs, run 100 steps for 64 thermostat seeds 5001 through 5064.
Gumol and GROMACS use distinct pseudorandom algorithms: seed numbers are
labels, not matched noise or evidence of independent random streams.
Use a 0.8 nm unshifted Lennard-Jones cutoff in both engines and a 1.0 nm
reference neighbor list, refreshed every step.

Sample steps 0, 50 and 100. Compare ensemble means rather than individual
stochastic trajectories. Check all sampled frame data and 10-Dof constraint
settings, require finite nonzero forces and nontrivial cell scaling, and verify
frame schedule and pinned executables. Compare mean box lengths within 5e-5 nm,
nearest-image mean atom positions within 0.002 nm, mean velocities within
0.02 nm/ps, mean physical forces within 0.05 kJ/mol/nm, mean kinetic energy
within 1.5 kJ/mol, and all mean pressure tensor components within 0.75 bar.
Use independent engine ensembles: unwrap each atom relative to its known
initial image before averaging; refuse displacement ambiguities. Record the
standard errors across seeds as descriptive data, not confidence guarantees.
Record all failed checks, warnings, reference settings, hashes and results.
The existing no-thermostat comparison supplies a prior control; it is not
reinterpreted as validation of this stochastic sequence. Allow only the
expected disabled-COM and Berendsen-barostat reference warnings.

These are investigation limits for a short, small synthetic system, not
statistical equivalence bounds or production acceptance criteria. Even a pass
cannot establish correct ensemble sampling, long-time stability, pressure
coupling in general, membrane observables or the study systems. No thresholds
may be adjusted after seeing results.
