# Full POPC finite-strain coordinate-precision follow-up

The [first normal-axis finite-strain comparison](full-popc-gromacs-strain-20261109.json)
agreed with the virial reconstruction within its pressure limit but failed
strain convergence: the two estimates differed by 0.220 bar against a 0.134
bar bound. It detected and corrected 159 and 79 cutoff-crossing pairs. Preserve
that result. Repeat the same physical settings, strain sizes, cutoff
corrections and acceptance limits using 12 decimal places in fixed-width G96
coordinates and cell lengths instead of 9. Independently decode the actual
double-precision GROMACS TRR positions and box, and require minimum-image
coordinate and cell read-back within 2e-12 nm. Check the TRR magic, version,
block sizes, atom count and precision; reject unsupported layouts. Use the
actual rounded endpoint geometry for the cutoff correction and volume.

This failure-motivated numerical follow-up is not an independent molecular
configuration. Even a pass is a static engineering comparison rather than
validation of trajectories, production pressure coupling or membrane sampling.
