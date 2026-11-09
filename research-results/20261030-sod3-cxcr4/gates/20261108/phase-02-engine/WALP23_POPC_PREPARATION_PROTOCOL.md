# Bounded exploratory WALP23/POPC preparation

After the static reference and bonded audits pass, attempt a fixed-cell
minimization of the repaired assembly with OpenMM's CPU platform. This is an
engineering preparation experiment, not a production workflow selection.
Use the exported Amber topology and its original coordinates, hydrogen-bond
constraints and rigid water, a 1 nm PME cutoff, requested Ewald accuracy
1e-6, and no long-range Lennard-Jones correction. Restrain peptide heavy
atoms to their initial coordinates with a 1000 kJ/mol/nm² periodic harmonic
potential. Use one CPU thread, at most 50 minimizer iterations, target force
tolerance 10 kJ/mol/nm, a 2 GiB address-space limit and a 180-second child
wall limit. These numerical settings are deliberately explicit and are not a
validated production configuration.

Check that the source hashes match the prior reference, the cell and all
coordinates and forces are finite, the fixed-cell potential energy decreases,
all constrained distances have relative error at most 1e-4, the minimum
intermolecular heavy-atom distance is at least 2 Å, and maximum unprojected
force is at most 5000 kJ/mol/nm. These are coarse preparation screens, not
claims of minimizer convergence or physical acceptance. Preserve failures,
runtime, memory and stderr. Save a candidate restart only after the screens
pass. The unprojected force includes restraint and constraint reaction effects.

The idealized peptide and insertion-generated lipid cavity remain unvalidated.
No dynamics, pressure or thermostat checks, membrane observables, equilibrium,
or sampling ensemble follow from this experiment.
