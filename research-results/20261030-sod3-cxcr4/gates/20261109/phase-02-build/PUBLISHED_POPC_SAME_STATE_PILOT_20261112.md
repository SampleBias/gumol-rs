# One-picosecond POPC same-state pilot

**Status: pilot and separate sensitivity control assessed.** The [pilot protocol](published-popc-same-state-pilot-protocol-v1.json)
specifies one 1,000-step, 1 fs fixed-cell NVE trajectory on a reconstructed
100 ns published frame. It requires original-source-topology GROMACS force and
reference-mesh comparisons on the same saved Gumol coordinates at steps 0,
100, 500 and 1,000, and records trajectory separation separately from force
agreement. The earlier failed separate-trajectory force criterion remains in
the [prior report](PUBLISHED_POPC_STRUCTURE_CONTINUATION_20261112.md).

A 10-step, four-thread native capacity measurement completed in 33.44 s. Its
initial positions and force components passed the frozen comparison and all
native constraint checks passed; its measured per-step speed was 1.39 times
the earlier one-thread 100-step case. The frozen rule therefore selected four
threads. This is a short local throughput measurement, not proof of long-run
scaling. The 1,000-step acquisition was then started, with a separate local
supervisor to run the final assessment after acquisition completes.

Preliminary, independently evaluated steps 0 and 100 passed every same-state
force component and reference-mesh screen. Step 0's maximum absolute force
difference was `0.01397 kJ/mol/nm`; step 100's was `0.01095 kJ/mol/nm`.
Both were within the prior absolute-plus-relative limit. The largest
reference-mesh difference was `0.000472 kJ/mol/nm`. These checkpoints are not
a completed trajectory or membrane acceptance. Their manifest SHA-256 values
are `ee52ae5c5b9808401a3d93de3b0bfe4eeaab8f571f084efb36dbe87f34656266`
and `175e066f40c6caac5e798ea40e6261801606cdb768c4537b503020a962e15ca7`.
The original reference outputs remain in the ignored generated data.

The preliminary step-500 check also passed all force-component and mesh
screens; maximum absolute differences were `0.01508 kJ/mol/nm` and
`0.0004802 kJ/mol/nm`, respectively. Its manifest SHA-256 is
`63ad87c98d80f80c44fec473e1914ac3ce2a5370b566fde2766f0969b67c764e`.

The native worker completed 1,000 steps in 1,454.39 seconds with all 25,856
constraints recorded on every step. The preliminary step-1,000 check passed
all same-state force and mesh screens; maximum absolute differences were
`0.01304 kJ/mol/nm` and `0.0004224 kJ/mol/nm`, respectively. Its manifest
SHA-256 is `b58d6b24582b1bc99a467a271d6a6f2e36f0bb07e6870d82673c68fed7952766`.
Sampled native temperatures were 303.15, 301.04, 302.17 and 299.97 K at
steps 0, 100, 500 and 1,000.

The GROMACS trajectory completed in 678.20 seconds. Its maximum constraint
error over 101 saved frames was `4.3073e-7`, within the `1e-4` limit. Final
same-state force and mesh checks passed at every checkpoint. At step 1,000,
the maximum coordinate-component difference between the two trajectories was
`0.24490 nm`, and the maximum velocity-component difference was
`7.6379 nm/ps`, exceeding the historical `1e-4 nm` and `0.01 nm/ps` short
trajectory limits. The original separate-trajectory force screen remains
unresolved, with 94,307 of 97,536 components exceeding its combined limit at
step 1,000. These are forces at different positions, not same-state force
disagreements. The same-state assessment manifest SHA-256 is
`d5e88f1cd81a1722b0cac902bd82c51b737c91a08ad0d5bdbf7c00330dd1ae2d`;
the raw acquisition manifest is
`d74f112818ff194efade3cca69cd3476e2ec3d4ce7e40ce962225a481bbfe224`.

A separately specified post-observation diagnostic found that at step 1,000
the RMS atomwise position separation was `0.02292 nm` across all atoms and
`0.03319 nm` for water atoms. This descriptive result does not establish the
cause of the divergence. Its manifest SHA-256 is
`b0f4ca9c84805eb9fcae08a3cb47a780236c94d64f703c6ac6bdd80691acdf3b`.
The exploratory phosphorus-plane separation changed from `3.82376 nm` to
`3.81491 nm` in this one fixed-box picosecond. The area is fixed by the box;
neither observation demonstrates convergence or equilibrium.

A separately frozen [GROMACS-only sensitivity control](published-popc-sensitivity-control-v1.json)
completed in 690.46 seconds from the same starting coordinates with a small
seeded velocity perturbation. The largest saved initial velocity-component
difference between the two GROMACS runs was `2.10e-6 nm/ps`; their sampled
constraint geometry passed. At step 1,000, their RMS atomwise separation was
`0.01350 nm` across all atoms and `0.01959 nm` for water, compared with
`0.02292 nm` and `0.03319 nm` for Gumol versus GROMACS. Substantial
divergence from a tiny perturbation within GROMACS makes sensitivity to
initial conditions a plausible contributor. This is a post-observation single
perturbation; it does not prove the cause, rule out an engine difference, or
change the failed separate-trajectory screen. Its manifest SHA-256 is
`ba0be922e65fa510564303f5ac4e33aa4e3ab5cacc78aaf338ddd01fe37935f2`.
All 336 pilot output hashes and all 20 control output hashes were verified.

Resource implementation note: the new protocol lists a 3,600-second maximum
for the GROMACS reference worker, but the reused acquisition runner actually
enforces its older 7,200-second per-worker limit. The native worker is bounded
at 7,200 seconds, and the supervisor has a three-hour acquisition wait. This
local CPU-only discrepancy must be considered when assessing the run; no paid
resource was launched.

The generated outputs, input snapshots and process records are under
`dev_archive/generated/phase2-zenodo-popc-reference-20261111/` in the
`same-state-pilot-*` directories. A fixed-cell one-picosecond trajectory,
even if all screens pass, cannot establish NPT correctness, long-term membrane
stability or Phase 2 completion.
