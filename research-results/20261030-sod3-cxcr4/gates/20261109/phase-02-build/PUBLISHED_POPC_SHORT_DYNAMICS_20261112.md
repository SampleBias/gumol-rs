# Short POPC dynamics comparison with original-topology GROMACS

Three independently seeded 10-step, 1 fs fixed-cell NVE investigations used
the constraint-projected POPC configurations from 100, 300 and 500 ns of the
published trajectory. Gumol used the converted Amber topology; double-precision
GROMACS used the original source topology. Both used the same recorded
post-setup native positions, 1 nm cutoffs, PME order 6 and constrained
hydrogen bonds and water. Gumol applied the homogeneous dispersion correction;
GROMACS did not, which leaves forces unchanged at fixed volume. The
[original protocol](published-popc-dynamics-protocol-v1.json) defines the
seeds, settings, sampled steps and limits.

The first controller was interrupted while GROMACS was running. Its first
native worker exited zero and its complete 10-step constraint history and
saved states were recovered after source, binary and file hashes were checked.
The interrupted GROMACS run has no recorded exit and was not counted. A
[recovery protocol](published-popc-dynamics-recovery-v1.json) preserved that
native result and used a fresh GROMACS output directory.

## Original comparison

All three unaligned GROMACS trajectories and all three native trajectories
completed. Their position and force checks at step zero passed, but GROMACS
saved velocities differed at step zero by up to 0.661, 0.747 and 0.868 nm/ps.
The subsequent separate trajectories diverged beyond the original screens.
Their native constraint histories passed every completed step, and sampled
GROMACS geometries remained within the 1e-4 relative limit. The original
result remains **unresolved**, not a dynamics pass. Its manifest SHA-256 is
8045a1b69ba9c3f31d12a5c18e7e1ecb3238d355a8a8f2013a2c073d81137711.
All 87 listed case-output hashes and all 30 pinned input hashes matched at
completion.

## Velocity phase follow-ups

After the first result, a direct independent constraint projection showed that
the recorded GROMACS step-zero velocity matched the native velocity plus a
projected force half-kick to within 3.8e-6 nm/ps. A separately documented
[100 ns follow-up](published-popc-gromacs-phase-followup-v1.json) supplied
the inverse projected half-kick as the GROMACS input velocity, then compared
the resulting saved state and trajectory against the unchanged native run.
The measured step-zero mismatch was 3.8e-6 nm/ps.

That phase alignment was then specified for the separately seeded
[300 ns](published-popc-gromacs-phase-300ns-v1.json) and
[500 ns](published-popc-gromacs-phase-500ns-v1.json) cases. Across all three
aligned follow-ups, every prespecified position, velocity and force-component
screen passed at steps 0, 1, 5 and 10. Each native run checked all 25,856
constraints every step; GROMACS geometry was checked on all 11 output frames.
The largest observed differences across all three aligned cases were:

- Position component: 1.85e-7 nm, against the 1e-4 nm limit.
- Velocity component: 2.53e-5 nm/ps, against the 0.01 nm/ps limit.
- GROMACS relative constraint error: 4.31e-7, against the 1e-4 limit.
- No force components exceeded the original absolute-plus-relative limits.

The first follow-up was post-observation, and the other two frames came from
the same published trajectory. They are useful related-state checks, not
independent ensemble replicates. The follow-up manifest SHA-256 values are:

- 100 ns: 56b57b4224d7f96745b75b26fe21b69fcb8a3f698e9de39a2d670acb3752240b.
- 300 ns: a17bbc329a78cd37a17a91cad000f3e500fe5818af1a6174b777bdf8dd34351a.
- 500 ns: 0190a2619a71601883d0a14614f0190fe2c917e2b74d9a57825a022249fc8eda.

All 63 listed follow-up output files matched their hashes. The native Rust
diagnostic example was subsequently formatted and the recovery controller updated to use
the archived original source snapshot when recovering the native output;
the original run's source and binary snapshots remain retained.

These are only 10 fs fixed-cell comparisons. They do not establish longer-time
stability, GPU execution, NPT pressure coupling, membrane equilibration,
WALP23 behavior, physical observables or Phase 2 acceptance.
