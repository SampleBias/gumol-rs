# Current-build water control: prospective protocol

**Scope:** bounded regression diagnostic, not ensemble, restart, membrane or
Phase 2 acceptance. The 14 November matched-water result used a source tree
whose nine simulation files differ from the current integrated-restart tree.
The original result remains attached to its original build. This control asks
whether the previous and current builds reproduce the same short seeded water
trajectory; it does not assume that their long-run ensembles are equivalent.

Use the recorded old `phase2_ensemble` executable and a separately built
current executable, the recorded 114-water topology and coordinates, and the
1 fs and 2 fs settings from replica 1 of the matched-water protocol. For each
timestep run 500 steps with no warmup, samples every 50 steps, five trajectory
checkpoints, the original seeds and matched-COM projection; retain pressure
proposals every 25 steps. Run each executable sequentially with one CPU thread.
The fixture uses isotropic molecular Metropolis pressure, shifted LJ without
dispersion and rigid TIP3P; it does not match the membrane model in all these
respects. Bound each process to 120 seconds and 4 GiB of address space.

Before running, verify the old binary and fixture against the historical
manifest, record both executable hashes, the exact current source revision,
settings and environment, and write to a new output directory. Check both
complete every step, all 342 constraints obey relative error `1e-4`, both
report 681 degrees of freedom and matched-COM projection, and both record 20
trials with matching accepted-trial totals. Compare all five matched
checkpoints component-wise: positions and box lengths within `1e-9 nm`, force
components within `1e-5 kJ/mol/nm`, energy within `1e-5 kJ/mol`; compare each
sample's temperature within `1e-6 K`, potential and kinetic energies within
`1e-5 kJ/mol`, volume within `1e-8 nm³`, and exact step/time schedule. Reject
non-finite, missing or differently shaped data. Compare recorded per-step
constraint bounds and trial totals, not unrecorded individual trial decisions.

Record failures and all output hashes, including both stderr logs. No tolerance
or case may be changed after inspecting the result; any retry uses a new
protocol and directory. Passing is only evidence of short deterministic
agreement for this fixture. A failure calls for investigation, not an
automatic diagnosis of the restart integration. Neither outcome replaces the
prespecified statistical and physical gates.
