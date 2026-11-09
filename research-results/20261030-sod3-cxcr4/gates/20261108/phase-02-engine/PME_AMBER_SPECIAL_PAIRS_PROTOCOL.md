# Experimental Amber PME special-pair comparison

After the unbonded higher-order PME probe, make an isolated research copy of
the PME-background candidate and change the Amber importer's fixed spline
order from 4 to 6. Keep the candidate's background and reciprocal selection,
10 Å cutoff, requested Ewald accuracy 1e-5 and target grid spacing 0.5 Å.
This is a test-only source patch, not a production default or public option.
Evaluate the existing neutral six-particle Amber fixture, four frames and
SCEE 1.2 and 2.0. The first five atoms form a zero-strength bonded chain;
explicit exclusions and scaled 1–4 pairs are defined by the Amber topology.

Compare every force component and energy change from frame 0 with the retained
pinned double-precision GROMACS direct-Ewald results in
`amber-ewald-pairs-post-repair.json`, using `0.01+1e-4|Fref|` kJ/mol/nm
and `0.01+1e-5|ΔEref|` kJ/mol. Independently construct an OpenMM Reference
direct-Ewald system from the declared charges and explicit list of excluded
and 1–4 pairs, without parsing the Amber topology. Check its 1e-9 versus
1e-10 energy convergence to `1e-7 kJ/mol` and compare its energy changes and
forces under the same limits. For each frame, compare Gumol's diagonal
atomic virial to minus the central derivative of OpenMM energy under affine
strain at 1e-4 and 5e-5. Require those derivatives to agree within
1e-4 kJ/mol and Gumol within `0.01+1e-4|Wref|`. Check that no ordinary
pair crosses the 10 Å cutoff under strain.

For frame 0 and SCEE 1.2, run two negative controls against the unchanged
reference: wrong SCEE 1.0 and a removed explicit 1–5 exclusion. Each must
cause at least one force component to exceed its tolerance. Record both
controls, all comparison values, reference convergence, sources, inputs,
binary hashes, commands, status and failures. Require every positive-case
reference and candidate comparison and both controls for a pass. This reused
synthetic fixture does not validate a realistic force field, production
pressure coupling, membrane dynamics, GPU or general mesh convergence.
