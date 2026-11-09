# Finer-mesh TIP3P trajectory follow-up

The minimized-fixture trajectories at 0.04 nm target PME spacing failed their
independent replay limits at both 1 fs and 2 fs. On 16 sampled states from
those same trajectories, the [same-state diagnostic](tip3p-same-state-diagnostic.json)
passed the existing force and pressure limits, supporting investigation of
accumulated numerical differences without proving their cause.

Repeat the identical minimized fixture, 500-step timesteps, explicit
constraints, initialization, coupling, cutoff, reference and all comparison
limits with a 0.02 nm target PME mesh spacing in Gumol. The interpolation
order stays 6 and requested accuracy stays 1e-9. Keep the 2 GiB virtual and
300-second per-worker bounds; preserve the first failures and exact earlier
source and executables. Capture and independently compare all 500 pre-step
states plus the final endpoint. This is a post-failure engineering follow-up,
not a held-out confirmation, production selection or ensemble validation.
