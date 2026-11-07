# Recorded wrapped-image jump comparison

Declare this targeted follow-up before running it. Use the previously observed
300 K six-atom boundary fixture, with the third component's two x positions at
15.0005 and -14.9995 Å, seed 11 for velocities, seed 17 for CSVR, 20 steps of
0.1 fs and one frame per step. This input was selected after observing the
unwrapped boundary transition, so it is not a blind prediction of a crossing.
Run the same input twice, once with the default trajectory representation and
once with `--wrap-trajectory`; compare the captured phase states, and require
the wrapped run's versioned record, capture and segment metadata to identify
the representation. Check both captures using `verify-diagnostic` and local
record pins. Such locally calculated pins are not independent authentication.

Run version-3 offline assembly analysis on the wrapped attempt with the same
three selections and anchored policy as the prior comparison. Verify all four
available digest pins. Decode both recorded TRRs with pinned GROMACS to G96
without periodic processing; check the frames, times, cells, TRR precision and
all snapshot identities. Require an actual recorded image jump of greater
than 29 Å between adjacent wrapped frames for representative atom 4, while
the corresponding default coordinates move by less than 0.1 Å. For all atoms
and frames, compare the wrapped output with independently centered modulo
images of the default output within `5e-6` Å to account for single-precision
TRR rounding near the boundary. Report the actual jump steps and values.

Independently enumerate bounded bond and link images and use the existing
NumPy SVD and centered RMSF oracle for each selection; compare all per-frame
Rg/RMSD and per-atom RMSF values with the prospectively declared `5e-7` Å
tolerance and times within `1e-8` ps. Require nondegenerate fits and non-rigid
motion above `1e-5` Å in each selection. Compare outputs against the recorded
wrapped TRR, not the default trajectory. Record input, source, executable,
trajectory and report hashes. Keep generated trajectories outside the repo.

This checks a particular synthetic image jump, not continuous no-jump
tracking, independent dynamics, study-model validity or production readiness.
