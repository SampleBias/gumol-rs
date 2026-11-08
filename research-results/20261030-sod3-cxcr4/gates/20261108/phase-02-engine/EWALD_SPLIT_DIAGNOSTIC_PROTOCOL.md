# Ewald split diagnostic on the existing POPC state

Before selecting a revised rule, isolate the effects of the splitting
parameter and reciprocal cutoff on the previously used 8,273-atom POPC state.
Use a temporary clone of the prior symmetric candidate and override only
`alpha` and `kmax` after normal Amber construction, retaining all exclusions,
1–4 scales and the 10 Å real-space cutoff. This is a diagnostic, not an
engine API or production change.

Run the Cartesian product of alpha `0.33930702122075557` and
`0.40147348170157293` Å⁻¹ with `kmax` 32 and 48. Compare all four against the
retained OpenMM Reference 1e-10 fixed-state result using the same total-energy
and force-component limits as the previous control. Also compare the 32→48
change at each fixed alpha, and the alpha change at each fixed kmax. The
fixed-alpha differences isolate reciprocal truncation in this implementation;
the fixed-k differences mix real and reciprocal alpha effects. Residuals at
larger k are consistent with, but do not by themselves prove, a real-space
tail or import discrepancy. Evaluate cancellation and cross-interactions;
retain all signed component differences, inputs, parameters and timings.

Check the original default case reproduces its recorded result and pin all
inputs. This is a post-hoc diagnostic of one existing state, not a held-out
test or validation of physical membrane dynamics. No longer trajectories.
