# Coupled projection failure: stage and precision follow-up

The first 20-step coupled-constraint investigation failed and stopped during
the branched case after non-finite pressure. Preserve that incomplete failure.
On its branched geometry and rounded bond targets, rerun matched projection
stages using the original masses `(12,1,14,16)` Da, a heavy-center control
`(1,12,14,16)` Da, and an equal-mass control `(12,12,12,12)` Da. Use the
original first cell, 1 fs, force and velocity inputs. At a common dense
initial state, independently evaluate the first velocity projection, drift
position projection, a prescribed diagonal post-scaling position projection
with factors `(0.9999,0.9999,1.0002)`, and final velocity projection. Feed
the same dense trial input to both OpenMM Reference and the KKT branch at
each stage so an earlier reference failure cannot contaminate later stages.
Record finite status, maximum differences, bond/radial residuals and net
projection impulse for every stage. Comparisons use the original 1e-9 nm and
1e-7 nm/ps limits and are reported separately for each mass choice; do not
assume a cause of an OpenMM failure.

Independently implement a general dense Decimal KKT position and velocity
solver at 60 and 80 digits for the same trials. Require the two precisions to
agree within 1e-40 in their numerical units and the binary64 dense solutions
to agree with the 80-digit reference within 1e-10 nm for positions and
1e-8 nm/ps for velocities. A negative control that omits the post-scaling
position projection must have a bond error above 1e-6 nm. The follow-up's
arithmetic checks pass only if all Decimal, binary64 and negative-control
requirements pass; OpenMM stage results are separately reported and are not
made a pass requirement after the observed failure.

This controlled stage investigation is not a pressure-coupled trajectory,
does not reverse the earlier failures, and does not establish the physical
pressure ledger, ensemble, production integrator or membrane validation.
