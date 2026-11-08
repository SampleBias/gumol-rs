# Phase 2: Amber electrostatic exclusions and 1–4 scaling

Predeclared static test on the fixed six-atom, neutral charged configurations
in `amber-ewald-pairs-fixture.json`. The first five atoms form a chain with
zero-strength bonded terms, while the sixth is independent. Amber excludes
bonded and angle pairs, explicitly excludes 1–5, and applies the SCEE factor
to 1–4 and 2–5. GROMACS is independently configured with `nrexcl = 3`, an
explicit 1–5 exclusion and two explicit 1–4 pairs. Test SCEE 1.2 and 2.0
against corresponding reciprocal GROMACS fudgeQQ factors. Lennard-Jones
coefficients are zero; all charges and coordinates are fixed by the fixture.

Both engines use direct three-dimensional periodic Ewald in a 4 nm cube with
a 1 nm real-space cutoff and no dispersion correction. Gumol's native Ewald
accuracy is `1e-8`; GROMACS uses `ewald-rtol = 1e-8`, an 80³ reciprocal grid,
double precision and one CPU thread. These code-specific accuracy settings
are not equivalent error guarantees. Verify the reference positions and
potential-energy label and units. Compare every force component and the change
in total Coulomb energy relative to frame 0 in each SCEE case, using the
Phase 1 bounds `0.01 + 0.0001 * abs(reference)` kJ/mol/nm for each force and
`0.01 + 0.00001 * abs(reference)` kJ/mol for each energy change.

Two controls use frame 0 and SCEE 1.2: an incorrect SCEE 1.0 and removal of
the explicit Amber 1–5 exclusion. Each must produce at least one force error
outside the same limit against the unchanged reference. Report all failures
and do not revise the fixture or limits after seeing results.

This case tests direct Ewald on one synthetic neutral charge pattern and
topology; it does not validate PME, real force-field systems, water,
constraints, pressure, dynamics or GPU execution. Development comparisons
do not constitute independent validation of the completed application.
