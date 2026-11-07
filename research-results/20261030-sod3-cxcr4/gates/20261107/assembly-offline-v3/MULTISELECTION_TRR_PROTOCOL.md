# Recorded TRR multiselection and non-rigid motion protocol

Declared before running the comparison. Generate a six-atom synthetic Amber
fixture with three bonded pairs, unequal masses and a fixed 30 Å cubic cell.
The root pair and one other pair straddle the x boundary, and the explicit
assembly graph links both remaining components to the root. Run the supported
isolated capture workflow for 20 steps of 0.1 fs, recording every step. Use
seed 11 for Boltzmann initial velocities and seed 17 for the CSVR thermostat,
with matching initialization and thermostat temperatures of 30 K and 300 K in
separate runs. These settings control initial conditions; they do not impose
predetermined displacements. The motions are synthetic diagnostic runs, not
scientific sampling or model parameterization.

For each run use version-3 offline analysis, including three distinct named
four-or-more-atom selections (whole assembly and two overlapping subsets).
Request each selection's mass-weighted Rg, unweighted fitted RMSD and per-atom
population RMSF. Require complete, nondegenerate fits and non-rigid motion in
every selection. Check the input and snapshot hashes, source and analysis
records, segment, policy, resolved selection indices, output completion, and
all digest pins returned by offline verification. The locally calculated pins
exercise integrity checks and are not independent producer authentication.

Use pinned double-precision GROMACS only as a decoder of the recorded TRR:
convert to G96 with nine decimal places in nm, no periodic processing, and
check frame order, times, fixed cell, input TRR precision and atom count.
Convert nm to Å. Independently parse the recorded Amber mass and bond flags.
For each frame enumerate neighboring Cartesian images, requiring unique
bond and link images under the recorded bounds. For each selection, fit its
own atoms to the corresponding first frame with independent NumPy SVD and
calculate fitted RMSF from centered coordinate differences; calculate Rg with
the recorded masses. Check every scalar frame and every per-atom RMSF value.
Before observing results, use absolute limits of `5e-7` Å per observable
and `1e-8` ps for time, accounting for G96 output rounding, eight-decimal Å
reporting and fit numerics. Require each selection's maximum reference RMSD
and RMSF to exceed `1e-5` Å. Reject missing, duplicate, non-finite or reordered
results; report per-selection errors and actual motion, including failures.

Record exact input and executable hashes, versions, commands and output
identities. G96 is a text representation of the recorded TRR, not a recovery
of precision absent from it. This is a synthetic analysis comparison, not an
independent simulation or proof of study-model, force-field, production,
triclinic, no-jump or periodic-SASA validity. Keep trajectories and binaries
outside the repository.
