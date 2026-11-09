# Interacting TIP3P pressure and thermostat trajectory investigation

An independently constructed 114-water periodic TIP3P fixture was used to
exercise 500 experimental constrained-pressure and thermostat steps at both
1 fs and 2 fs. A first Amber export omitted the periodic box; its setup
[failure](tip3p-molecular-trajectories.json) and the corrected cell audit are
retained. Independent XML-to-Amber checks covered masses, charges, active LJ
parameters and exclusions, but are not a complete force-field audit.

The original unminimized water trajectories failed the independent OpenMM
replay limits and started at implausibly high temperatures after the initial
half-kick. A separately minimized fixture started at 303.09 K and 303.03 K,
respectively, but its [1 fs](tip3p-minimized-independent-reference-1fs.json)
and [2 fs](tip3p-minimized-independent-reference-2fs.json) independent
replays also failed their predeclared force and pressure comparisons as the
trajectories separated. The 1 fs force limit first failed at step 56 and
pressure at step 257; the 2 fs force limit first failed at step 28 and
pressure at step 94. These failures remain open.

At 16 sampled states taken directly from the two minimized Gumol trajectories,
the [same-state investigation](tip3p-same-state-diagnostic.json) found no
force or pressure component outside the original limits. This indicates that
accumulated differences matter; it does not prove their cause or turn the
failed replay into a pass. OpenMM direct-Ewald calculations at two requested
accuracies also [converged](tip3p-reference-convergence.json) at the initial
and final state of both trajectories. A finer-PME follow-up is recorded
separately and is motivated by these failures.

The [0.02 nm PME follow-up](TIP3P_FINER_PME_FOLLOWUP.md) reduced the initial
maximum force-component difference from 0.00966 to 0.000894 kJ/mol/nm, but
the uninterrupted [1 fs](tip3p-finer-independent-reference-1fs.json) and
[2 fs](tip3p-finer-independent-reference-2fs.json) replays still failed
their original limits. The first force failures occurred at steps 308 and
160; the 2 fs pressure limit first failed at step 386. A finer mesh is a
failure-driven diagnostic and does not select a production configuration.

A separate matched-state local-step investigation passed all 500 transitions
at [1 fs](tip3p-local-step-1fs.json) and [2 fs](tip3p-local-step-2fs.json).
At every saved state it independently recalculated XML/OpenMM forces,
cutoff-corrected pressure, thermostat scaling, constrained drift and cell
scaling before comparing the next state, including the final endpoint. The
largest local position difference was 4.47e-9 nm, velocity difference
6.56e-7 nm/ps, and pressure difference 0.0197 bar across both cases. The
reference was reset at each step, so these passes diagnose local agreement;
they do not replace the failed uninterrupted replays or establish an NPT
ensemble.

The first finer-mesh force failures were independently reproduced at
[step 308](tip3p-first-failure-trace-1fs.json) and
[step 160](tip3p-first-failure-trace-2fs.json). At those frames the maximum
periodic position difference between trajectories was about 1.2e-6 nm, no
ordinary pair differed in cutoff membership, and every same-state force
component met the original limit. This rules out a cutoff-membership change
as the immediate trigger at those two frames; it does not establish the cause
of all later trajectory divergence or justify changing the failed limits.

The [1 fs](tip3p-gpu-threshold-followup-1fs.json) and
[2 fs](tip3p-gpu-threshold-followup-2fs.json) device-required runs matched all
501 CPU states on a GTX 1650 with 1,001 pair and Coulomb device evaluations
and no fallback. The first GPU attempt failed because the default performance
profile rejects systems below 500 atoms; the passing diagnostic explicitly
overrode that threshold to 342 without changing the product default. GPU/CPU
agreement does not resolve the independent-reference failures. The
failure-driven 0.02 nm PME follow-up also passed device/CPU comparisons at
[1 fs](tip3p-gpu-finer-1fs.json) and [2 fs](tip3p-gpu-finer-2fs.json), with
the same no-fallback counter requirements and all 501 states compared.

These are short, related, nonequilibrated water trajectories. They do not
validate a membrane, correct NPT sampling, production precision, hardware,
timestep or an equilibrium thermostat. The pressure and temperature vary
substantially. Full captured trajectories, fixture coordinates and executable
copies are retained under the ignored `dev_archive/generated/` directory;
the machine records contain their hashes and resource measurements.
