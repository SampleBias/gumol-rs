# Axis-permuted Ewald and pressure-convention design

Test the existing Ewald implementation and the previously tested isolated
long-axis variant; do not implement or evaluate a new solver or barostat
candidate. The latter is an existing diagnostic control, not an accepted fix.

Use two particles of mass 12 Da, charges +1 and −1 e, no Lennard-Jones terms,
bonds, exclusions, dispersion correction or dynamics. The original orthorhombic
cell is `(31, 33, 80)` Å. Use two fractional configurations:
`[(.12,.23,.21), (.22,.26,.25)]` and
`[(.13,.23,.11), (.35,.62,.59)]`. Apply all six permutations of axes to the
box and coordinates, preserving particle labels. Use a 10 Å direct-space
cutoff, one CPU thread, and nominal Gumol accuracies 1e-5 and 1e-7.

Independently calculate Coulomb energy and forces with a NumPy real/reciprocal
sum at each Gumol alpha, including the self term, using complete symmetric
reciprocal cubes of 48 and 56 indices per axis. Require these reference sums
to agree to 1e-8 kJ/mol in energy and 1e-7 kJ/mol/nm per force component.
Use separately constructed OpenMM CPU direct Ewald at tolerance 1e-9 as a
second reference, with the same cell, positions, charges and cutoff. Require
the converged NumPy result to agree with OpenMM within
`0.01 + 1e-5*abs(reference)` kJ/mol for energy and
`0.01 + 1e-4*abs(reference)` kJ/mol/nm per force component. Different splitting
parameters and Coulomb constants are acknowledged, not assumed identical.
Apply those same bounds to each Gumol arm versus OpenMM. Independently require
each arm's energy to be invariant under permutation within 1e-8 kJ/mol and
its rotated-back force components within 1e-7 kJ/mol/nm. Record all failures;
the entire study passes only if references, baseline and control pass every
case. These are static synthetic checks, not production acceptance criteria.

Separately write an explicit **proposed** post-scaling convention covering
coordinate images, position and velocity projections, the impulse ledger,
pressure timing and failure behavior. Check its elementary identities on
isolated constrained dimers against an independently evaluated reference.
Those identities do not establish equivalence to GROMACS, correct ensemble
sampling, or a validated pressure convention. Do not implement it in Gumol or
run a new membrane capture. Reviewer selection remains deferred.
