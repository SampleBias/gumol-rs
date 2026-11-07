# Recorded simultaneous multiaxis image jumps

Declare this targeted synthetic follow-up before running it. Use the associated
six-atom, three-component fixture, 30 Å cubic cell, unequal masses, 300 K,
velocity seed 11, CSVR seed 17, 20 steps of 0.1 fs, and one TRR frame per
step. The starting geometry and target axes are chosen using the earlier
fixture's observed seeded motion; this is a calibrated software diagnostic,
not a blind prediction or a study protocol.

First capture and verify an unwrapped calibration trajectory. Decode its
actual single-precision TRR through the pinned double-precision GROMACS G96
converter. For each declared component representative and axis, compute the
midpoint of its decoded positions at steps 10 and 11. Translate both atoms of
that component along that axis by the difference between the +15 Å plane and
that midpoint. Require finite, nonzero movement toward the plane and shifts no
greater than 0.02 Å. Make exactly this one calibration adjustment; do not
iteratively tune the fixture after observing the validation runs.

Run the calibrated input twice, with the default and opt-in wrapped output,
and verify the source and capture records. The captured simulation bundles
must match. Require actual wrapped jumps larger than 29 Å for the root atom on
x, the second component's representative on y, and the third component's
representative on z, all between steps 10 and 11. Each corresponding unwrapped
displacement must be below 0.1 Å. Validate every wrapped coordinate against
the centered image of its corresponding recorded unwrapped coordinate within
`5e-6` Å, accounting for single-precision TRR rounding. Report all detected
image jumps, including those of non-representative atoms.

Use the recorded wrapped trajectory for version-3 offline analysis with the
previous three selections and explicit assembly policy. Verify its four local
digest pins, decode and check the TRR, enumerate bounded bond/link images, and
independently calculate each selection's mass-weighted Rg, fitted RMSD and
centered RMSF. Check every reported value against the earlier `5e-7` Å
observable and `1e-8` ps time limits; require nondegenerate fits and at least
`1e-5` Å of fitted motion in each selection. Record the calibration and
validation inputs, shifts, commands, hashes, frame data and actual outcomes.
Treat a missing, late or differently timed jump as partial evidence rather
than adjusting the fixture silently. Local pins are not authentication.

The root's image may change by one full cell and the assembly policy acts
independently on each frame. This is a synthetic test of the recorded workflow,
not continuous no-jump reconstruction, independent dynamics, or study-model
validation. Keep generated trajectories and binaries out of the repository.

## Clarification recorded after the first complete run

The harness also compares independently reconstructed root-relative positions
from the two recorded representations, using an absolute `2e-5` Å limit. That
check and limit were implemented before the first complete run; they are
stated here after observing its output. This extra comparison does not test
continuous no-jump tracking or independently verify Gumol's internal images.
