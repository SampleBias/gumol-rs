# Revised Ewald rule: prospective related-state test

After the fixed-state split diagnostic, test a separate isolated research
variant of the prior symmetric rule. For requested accuracy `ε`, use the prior
parameter-selection algorithm with an internal selection tolerance
`ε_effective = 0.01 ε`; retain the existing real-space cutoff, symmetric
reciprocal enumeration, exclusions, 1–4 scales and 96-index diagnostic cap.
Require finite `0 < ε < 1`, `ε_effective > 0` and finite positive cutoff.
This is a conservative heuristic motivated by the split study, not a
mathematical bound or a change to production defaults. At ε=1e-5 it chooses
exactly the same parameters as the previous candidate did at 1e-7; record
that relationship rather than presenting it as an independent discovery.

Test each of the three pre-generated, hash-pinned rigid-residue perturbations.
Use the revised variant and the previous candidate at requested ε=1e-5,
OpenMM Reference direct Ewald at 1e-10 with the matching Amber settings, and
an OpenMM Reference 1e-9 convergence check on each state. Apply the existing
`0.01 + 1e-5 |Eref|` energy and `0.01 + 1e-4 |Fref|` per-component force
limits. The revised rule passes only if all reference-convergence and revised
checks pass on all three configurations. Report the old variant separately,
even if it passes. Record all snapshots, hashes, timings, peak child RSS and
failed/incomplete cases; bound each process to 180 seconds.

These configurations are unseen but closely related to the training state.
They are fixed Amber inputs, not independent models, force-field validation,
membrane sampling, pressure verification or production readiness.
