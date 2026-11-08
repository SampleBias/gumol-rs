# Legacy barostat: post-hoc offset audit

**Result: relabeling the saved frames by one step does not make the reused
failed comparison meet its original limits.** This is a
[retrospective audit](LEGACY_BAROSTAT_ALIGNMENT_AUDIT.md) of the already
failed constrained-dimer dataset, not a new reference trajectory or a repair.
The [record](legacy-barostat-alignment-audit.json) retains the four original
1/2 fs isotropic and semi-isotropic cases, their hashes, scales and diagnostic
errors.

In each case, Gumol applied a unit scale on its first recorded step while
holding the next scale for later application. The pending scale was close to
the reference's first scale in the semi-isotropic case and differed by up to
`4.45e-7` in the isotropic case. To inspect the delay, the audit compared Gumol
steps 2 and 3 with GROMACS steps 1 and 2. **Those are different physical
times**, so the comparison cannot validate a corrected algorithm. Even with
that offset, the maximum cell, position and scalar-pressure differences in
each case exceeded the original investigation limits. Across cases, the
largest errors were approximately `1.07e-4 Å`, `4.93e-4 Å` and `0.533 bar`.

This observation rules out treating an index shift of these saved outputs as a
validation. It does not prove what would happen if the integrator's scale
application were actually moved, isolate a unique cause, or validate a
constraint-virial convention. The existing barostat mismatch, production
pressure-coupling behavior and membrane gates remain open. No application
barostat behavior was changed by this audit.
