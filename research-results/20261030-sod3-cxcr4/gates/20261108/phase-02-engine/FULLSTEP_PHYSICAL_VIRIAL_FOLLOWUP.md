# Post-hoc full-step physical-virial audit

For every retained full-step state from both projection branches, reconstruct
the balanced constant-force potential `U(q) = −Σ_i F_i·q_i` on the selected
whole-molecule image. Compare all six independent symmetric finite-strain work
components with the recorded physical virial to 1e-8 kJ/mol. Independently
reconstruct pressure from the recorded kinetic, physical and four impulse
moments and the cell volume to 1e-9 bar. Check the stored cell scale against
the specified lagged feedback formula. Pin the prior report and reference
source. Preserve the original water constraint failure and all its bounds.

This is a post-hoc algebraic sign, units and timing check on synthetic constant
forces. It does not establish that the proposed pressure estimator represents
a physical ensemble or validate long-range or periodic interaction virials.
