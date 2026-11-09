# Coupled hydrogen branch against GROMACS pressure dynamics

Compare the actual experimental synchronized Gumol pressure-coupled sequence
with independent double-precision GROMACS 2024.5 on the five-atom interacting
hydrogen-branch fixture from the fixed-cell NVE comparison. Use a C center
bonded to three H atoms (three 0.109 nm constraints), an X atom with a C–X
Lennard-Jones interaction (sigma 0.30 nm, epsilon 0.40 kJ/mol, cutoff
0.8 nm), no charges and no other physical forces. Use two orthorhombic cells,
the existing branch initial velocities and periodic-boundary crossing, and
1 and 2 fs timesteps. Generate explicit high-precision common initial GRO
coordinates and velocities; record fixture hashes and input contents.

Use 100 steps in each of four cases, GROMACS `md-vv`, semi-isotropic
Berendsen pressure coupling with lateral/normal targets 110/90 bar,
compressibility 0.003 bar^-1 and coupling time 1.3 ps, no thermostat, center
of mass removal or dispersion correction. Use explicit LINCS constraints,
single CPU thread and require the reference log to identify the constraint
algorithm and modular simulator. Save Gumol states at each step and GROMACS
position, velocity, force, cell and pressure at ten-step intervals. Match
times, apply nearest periodic images to coordinate differences, verify input
and processed settings, record all preprocessing warnings and reject
unexpected warnings or nonfinite values. Compare position/cell within 1e-6 nm,
velocity within 1e-4 nm/ps, force within 1e-5 kJ/mol/nm and each absolute
pressure component within 0.005 bar. Require nonzero initial physical force,
motion, constraint virial and actual cell scaling; record constraint geometry
of both engines at sampled states without treating postscale bond errors as
implicitly acceptable. All four cases must meet all comparisons.

This explicitly checks the existing experimental barostat's pressure timing;
it does not test the proposed postscale impulse convention, legacy barostat,
thermostat, actual membrane or study force field, GPU, NPT sampling, or an
approved production configuration. Preserve failures and source, binary,
fixture, library and input-setting hashes. Raw runs may remain transient.
