# Version 3 recorded-TRR observable comparison

Declared before running the comparison. Generate a deterministic four-atom,
two-bonded-component Amber fixture in a 30 Å orthorhombic cell, with the first
component and the assembly crossing the x boundary. Use unequal masses
12, 14, 16 and 10; a non-collinear four-atom selection; velocity seed 11;
CSVR seed 17; 300 K; 20 steps at 0.1 fs; one TRR frame per step; and the
explicit two-component assembly policy with a 2 Å bond bound and 3 Å link
bound. These parameters create a short software fixture, not a physical model
or a study protocol. Analyze RMSD, RMSF and Rg in one version 3 offline record
and verify it using hashes calculated by the harness and supplied to the CLI.
Those locally calculated pins exercise the pin checks; they are not independent
authentication of the producing program.

Read the exact recorded TRR snapshot with the pinned double-precision
GROMACS 2024.5 `gmx dump`, using it only as an independent trajectory decoder.
Record its actual numeric output precision and version and reject unexpected
frame counts, atom counts, step order, times, cell, non-finite values and
changed file identities. Independently parse the recorded Amber topology's
mass and bond fields, check their hash against the offline source record, and
check the snapshotted policy and resolved selections. For each decoded frame,
enumerate Cartesian images of each bond and of the linked components; require
a unique placement within the explicit bounds. Use NumPy SVD with an
unweighted rotational and translational fit to the first frame for per-frame
RMSD and per-atom population RMSF; compute Rg with topology masses. Confirm the
fit is non-degenerate and the series moves by more than text rounding.

Before observing results, use absolute limits of `2e-4` Å for each per-frame
RMSD and Rg and each per-atom RMSF, and `1e-8` ps for reported frame times.
The coordinate bound allows for GROMACS diagnostic decimal output and the
eight-decimal Å report; it is a synthetic software comparison tolerance, not
a scientific acceptance criterion. Record per-frame differences, maximum
differences, input and executable hashes, versions, steps and exact commands.
Fail on missing, duplicate, non-finite or incorrectly ordered report data.

The first complete comparison ran with the inherited thread environment and
passed. For the recorded repeat, set `RAYON_NUM_THREADS=1` and
`OMP_NUM_THREADS=1` for reproducibility; the fixture and numerical tolerances
above were not changed in response to the observed results.

The NumPy reference is independent of Gumol's assembly and analysis routines;
GROMACS decodes the same TRR but does not independently simulate or image this
assembly. This check does not validate a force field, study model, production
sampling, multicomponent MD-engine imaging, triclinic geometry, no-jump
continuity or periodic SASA. Generated trajectories and executables remain in
temporary directories and are not committed.
