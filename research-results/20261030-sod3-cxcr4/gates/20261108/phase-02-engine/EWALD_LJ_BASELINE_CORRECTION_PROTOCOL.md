# Baseline-aware cutoff correction follow-up

The first synthetic cutoff-correction test met its broad 0.01 bar limit, but
the outside-cutoff case retained a roughly 0.00356 bar bias: the first
formula continued the inside-cutoff pair term through both endpoints even
when the unstrained pair was outside. Preserve that result and correct the
method before using it on POPC.

For each ordinary pair, let `I0`, `I+`, `I-` be cutoff membership at the
unstrained, positive-strain and negative-strain states; `U+` and `U-` are
the full analytic direct Ewald plus Lennard-Jones pair energies at the two
strained distances, including when outside the cutoff. Correct the OpenMM
energy difference as

`(E+ - E-) + (I0 - I+)*U+ - (I0 - I-)*U-`.

This continues the actual unstrained cutoff branch through both endpoints,
including a double crossing. Repeat both inside and outside synthetic cases
with exactly the earlier settings, large and small strains, and independent
OpenMM reference. Require the no-crossing reference difference <1e-4 bar,
each corrected large-strain pressure within 2e-4 bar of the tighter
no-crossing result, and raw crossing error >0.1 bar. Check both endpoint
orders, baseline inside/outside, no crossing and a synthetic double crossing.
Record prior failure/bias and all new results. Do not apply the method to
POPC unless these stricter checks pass.

This remains a synthetic finite-difference accounting check, not a force
field, electrostatics, membrane or production validation.
