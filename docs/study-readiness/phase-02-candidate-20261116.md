# Phase 2 local development candidate — 16 November 2026

This records a development candidate, not a production selection or a frozen
full-workspace identity. Git HEAD is `08d7ff361fb42d30dc3d725964c6b651f31e1d57`;
the worktree contains tracked modifications and untracked inputs. Relevant
source and binary hashes for the accepted-restart run are recorded in its
local manifest. `gumol-sim/src/md/constraints.rs` has SHA-256
`a17379eb0cd2e4b7f86c264275392b610eff7489f66bd4ab157a0e0273a7bbe4`.
Changes to sources, toolchain, system inputs or settings require affected
comparisons to be repeated.

The local full-membrane controls use CPU, Rust 1.97.0, release build with
`pme`, orthorhombic full POPC and WALP23/POPC saved states, 1 fs
velocity-Verlet, hydrogen-bond constraints, seeded CSVR at 303.15 K and
semi-isotropic experimental molecular Monte Carlo at 1 bar. Their Amber
setup uses a 10 Å cutoff, PME order 6, 0.5 Å spacing, requested accuracy
`1e-9`, unshifted LJ and dispersion correction. Per-step constraints and
output settings, reference engines, exact seeds, inputs and limits are in
the [evidence matrix](phase-02-evidence-matrix-20261116.md) and individual
protocols. The 1 ps pilot used a pressure interval of four; the conditional
restart controls use one. These settings must not be conflated.

The 2 fs synchronized pressure geometry guard remains failed in the scoped
branched test. Whether any 2 fs route, GPU path, alternate pressure path,
hardware, cell shape, final thermostat/momentum convention and production
settings are selected remains undecided. There is no qualification of actual
SOD3 metal systems or complete CXCR4/membrane models. Production inputs,
precision, performance, restart boundaries, reference environments and
physical criteria must be selected and verified as required by the
[closure plan](phase-02-closure-plan.md).
