# Accepted-proposal membrane restart control

Prospective bounded engineering check, 16 November 2026. Use the current
constraint-order candidate, the previously captured eight-step candidate
trajectories, their checked full POPC and WALP inputs, and the existing NPT
restart example with a split after step 4. Both retained candidate trajectories
record acceptance at that step. Run each system serially with one thread, a
6 GiB address-space bound, and a 600-second wall limit per case. Preserve all
results, including failures, in a new output directory.

Require all eight states and constraint counts to match the uninterrupted
candidate trajectory. Apply the existing restart limits: maximum absolute
position error 1e-4 nm, velocity error 0.01 nm/ps, box error 1e-8 nm, and
relative constraint error 1e-4. Verify retained manifests, inputs and baseline
captures against their recorded hashes, snapshot source and executable hashes,
and check that these do not change during the run. Report errors and missing
states as failures. This compares related simulations from the same engine;
it does not independently validate sampling, long-time restart, GPU execution,
or membrane physics. Acceptance of the fourth proposal is based on the
retained uninterrupted trajectory; the comparison does not directly audit the
resumed random stream or proposal counters.
