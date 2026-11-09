# Diagnose TIP3P trajectory divergence at matched states

The minimized 1 and 2 fs trajectory replays failed force and pressure limits
after initially close agreement. To distinguish same-state force/pressure
differences from accumulated trajectory separation, independently evaluate
the exact Gumol positions, velocities and cell at saved steps 0, 25, 50, 100,
200, 300, 400 and 499 for each timestep. Use the same XML force field,
OpenMM Reference direct-Ewald accuracy 1e-10, 0.7 nm cutoff and
cutoff-corrected molecular pressure as the failed replays. Reuse the original
force-component and pressure bounds; require finite, complete states and
record all failures and first offending components. Pin the two failed
reference reports and original trajectory outputs. Use one CPU thread, a
2 GiB virtual-address-space cap and a 180-second wall limit.

This failure-driven diagnosis samples states from the same two related runs;
it does not replace the failed trajectory comparisons or establish ensemble
accuracy. It is not a prospective held-out confirmation.
