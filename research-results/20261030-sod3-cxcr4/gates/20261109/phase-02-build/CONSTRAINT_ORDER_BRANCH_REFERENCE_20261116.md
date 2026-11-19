# Constraint-order candidate: branched-system reference protocol

Test the isolated [sorted-constraint candidate](WATER_CONSTRAINT_ORDER_CANDIDATE_20261116.md)
against independent references using the existing, previously specified
five-atom three-hydrogen branch fixtures. The candidate is based on Git HEAD
`08d7ff361fb42d30dc3d725964c6b651f31e1d57` plus the retained single
[ordering patch](water-constraint-order-candidate-20261116.patch). Do not
change the main engine, historical result, fixture, settings or limits.

Build separate release examples from the candidate tree with Rust 1.97.0.
For NVE, reuse the prior [2,000-step protocol](../../20261108/phase-02-engine/HYDROGEN_BRANCH_GUMOL_NVE_PROTOCOL.md)
and its comparator: both cells at 1 and 2 fs, every-step position, velocity,
force, energy, bond and energy-drift limits; OpenMM Reference propagates
independently after initialization from the candidate's post-setup state.
All four cases must complete and pass the unchanged numerical limits.

For pressure, reuse the [100-step protocol](../../20261108/phase-02-engine/HYDROGEN_BRANCH_GMX_PRESSURE_PROTOCOL.md)
and processed-settings comparator: both cells at both timesteps, matching
force, velocity, positions, cell and absolute pressure every ten steps,
including the original sensitivity and warning checks. Recover the exact
double-precision GROMACS binary and shared library from retained snapshots
only if both SHA-256 values match the earlier
[settings audit](../../20261108/phase-02-engine/hydrogen-branch-gmx-settings.json). Record
the full version, reference paths, hashes, runtime environment, settings,
every case's outcome and failures. Run each subprocess with its existing
120-second bound and one CPU thread; retain a new output directory and do not
overwrite prior outcomes.

Record the largest saved-state bond error and report separately whether it
meets the established `1e-4` relative constraint guard. The old GROMACS
comparison's numerical-pressure pass did **not** pass that guard at 2 fs;
no passing pressure comparison automatically accepts saved geometry. A failure
remains failed, even if later repeated with a new protocol. These bounded
synthetic CPU comparisons are not tests of molecular Monte Carlo NPT,
thermostats, full membranes, GPU, physical ensembles or Phase 2 acceptance.
