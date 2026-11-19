# Same-binary water repeat: prospective protocol

The separately recorded current-build control found a 2 fs step-500 mismatch.
Its cause is unknown. To distinguish within-executable repeat variability from
differences between the two binaries, repeat each executable twice on the same
host, sequentially, using the 2 fs replica-1 fixture, seed triplet and the
500-step settings and resource limits of the original control. Verify both
executable hashes, fixture hashes and the failed control manifest before
starting, and retain all outputs in a new directory.

Use the same comparisons, checks and tolerances as the
[original control](CURRENT_BUILD_WATER_CONTROL_20261116.md), including all
five checkpoints, all ten sampled observables, 20 trial counts, accepted-trial
totals and full per-step constraint histories. Compare each binary's two
repetitions with each other; do not compare just one repeat to a different
binary or change the original result. Record both results even if one fails,
along with hashes, complete case outputs, errors and commands.

If both same-binary comparisons pass while the cross-build comparison failed,
the observed discrepancy is not reproduced by these same-binary controls;
it does not establish whether source, compiler, build environment or some
other factor caused the cross-build difference. A failed repeat reveals
within-binary variability in this bounded setup but does not explain its
cause. Neither outcome establishes ensemble or Phase 2 acceptance.
