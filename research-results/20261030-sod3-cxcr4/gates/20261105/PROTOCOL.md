# Prospective short seeded POPC diagnostic

This protocol was written before running the new configurations. It is an
engineering diagnostic, not membrane equilibration, scientific validation, or
a protein candidate screen. The three simulations start from the same source
configuration and differ only in generated velocities. They are not independent
equilibrated samples.

Use the checksum-verified source GROMACS topology and GRO, GROMACS 2024.5
double precision CPU, and the restored-pair Amber conversion documented on
2026-11-04. Run three 2 ps, 2 fs, 303 K NVT trajectories, with separately
generated velocity seeds 51101, 51102, and 51103 and stochastic thermostat
seeds 52101, 52102, and 52103. Use a velocity-rescale thermostat, hydrogen-bond
constraints and SETTLE, a 1 nm cutoff, PME, and no dispersion correction.
No barostat is used. These choices are for force-comparison diagnostics, not a
claim of an appropriate lipid production protocol. Record the simulation MDP,
checksums, software, warnings, actual run length and timings.

At the end of each run export a high-precision coordinate frame, verify its
atom order against the original GRO and the converted Amber topology, and
compare a static Gumol snapshot against a native GROMACS rerun at the same
coordinates, using the 2026-11-04 fine rerun settings and the documented
subtraction of Amber water harmonic terms. Run OpenMM on the same Amber frame.
Record coordinate round-trip error and component and per-atom force differences.

For this diagnostic only, flag any frame with a nonfinite energy or force,
force-component RMS difference above 0.01 kJ/mol/nm, maximum per-atom force
difference above 0.2 kJ/mol/nm, or absolute total-energy difference above
1 kJ/mol after subtraction of water harmonic terms. These preliminary
investigation triggers are deliberately above the previously observed static
numeric differences; they are not externally validated scientific acceptance
limits and cannot close the membrane gate. Report all results, including
failures, and do not revise these triggers based on their outcome.

The native GROMACS reference also has mesh uncertainty: compare at least the
previous 1e-12/0.035 nm and the finer 1e-14/0.025 nm settings on one new frame.
Even if all triggers are met, separate equilibrated simulations, sensitivity
analysis, lipid area/thickness and pressure validation, and a WALP23 gate
remain necessary before using the system for protein studies.

Post-run implementation note: `gmx trjconv -ndec 9` still produced three-decimal
GRO positions on this installation. Therefore the actual comparisons use
`gmx_d traj -ox -fp` to export the double-precision TRR positions, reconstruct
whole bonded components, and only then write a high-precision GRO for reruns.
The initial rounded and broken-molecule comparisons were discarded; see the
results record for details.
