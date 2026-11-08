# Post-hoc pressure-feedback decomposition

After the matched-reference comparison, inspect saved steps zero and one in
both Gumol arms. Confirm identical step-zero pressure and identical step-one
cell volumes. At step one, compare the pressure-tensor difference to twice the
position-projection virial difference divided by the common volume, using
16.60538783 bar nm³ per kJ/mol. Record the remainder, which includes changes in
the other terms and numerical precision. For this diagnostic use tolerances
1e-9 bar for identical initial pressure, 1e-12 nm per cell length and 1e-4 bar
for the residual decomposition. Inputs and raw command logs must match hashes
in the original experiment record.

This post-hoc check describes the tested two-dimer states and does not include
the omitted post-scaling impulse in pressure or establish a correct convention.
