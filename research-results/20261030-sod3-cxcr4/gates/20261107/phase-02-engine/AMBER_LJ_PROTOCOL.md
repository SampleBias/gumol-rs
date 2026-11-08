# Phase 2: neutral Amber Lennard-Jones import reference

Predeclared synthetic CPU test. Six neutral carbon-type atoms occupy four
fixed configurations in a 4 nm periodic cube. Five form a chain with four
zero-strength bonds, three zero-strength angles and two zero-strength proper
torsions; the sixth is independent. These terms define topology, not dynamics.
Atom pairs 1–4 and 2–5 are scaled; pair 1–5 is explicitly excluded. Ordinary
interactions with atom 6 remain active. Each configuration is tested with Amber
SCNB 2 and 4, corresponding to GROMACS fudgeLJ 0.5 and 0.25. The fixture fixes
Lennard-Jones parameters, positions and unit conversions. Both engines use a
1 nm cutoff without switching or dispersion correction; all active distances
are within the cutoff. No Coulomb, constraints or thermal sampling is tested.

Construct Amber A/B parameters and GROMACS sigma/epsilon independently from
the fixed values in the fixture. Run pinned double-precision GROMACS CPU
zero-step calculations with one thread, and Gumol's Amber importer with CPU
neighbor lists. Check GROMACS output coordinates, component labels and units.
Compare every force component and the change in summed LJ energy relative to
frame 0 in each SCNB case, using the approved Phase 1 limits: force error at
most `0.01 + 0.0001 * abs(reference)` kJ/mol/nm and energy-change error at
most `0.01 + 0.00001 * abs(reference)` kJ/mol. Record all values and failures.

Two predeclared negative controls use frame 0 and SCNB 2: one incorrectly
sets Amber SCNB to 1, and the other removes the explicit 1–5 exclusion. Each
must cause at least one force component to fail the same tolerance against
the unchanged reference. A failed positive comparison or insensitive control
is reported as a failure, not repaired by changing the fixture or criteria.

The reference is an independently configured engine, not independent
validation of the completed application. This synthetic case cannot establish
correctness of charged systems, PME, real force fields, water, metal sites,
constraints, pressure, trajectories, GPUs, or SOD3/CXCR4 production settings.

The initial observation is retained separately. The repeated result uses the
same fixture and criteria after formatting the Rust example and adding
reproduction commands to the report; no physical inputs were changed. The
temporary artifact paths in the reports describe the execution host and are
not a durable store for the raw intermediate trajectory files. The report
contains per-component values, command lists, hashes and the pinned sources
needed to repeat the small calculation.
