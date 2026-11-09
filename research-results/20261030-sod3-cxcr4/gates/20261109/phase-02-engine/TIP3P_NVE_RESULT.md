# Constrained TIP3P fixed-volume trajectory result

The minimized 114-water fixture completed 5,000 constrained, fixed-volume
steps at each timestep: [5 ps at 1 fs](tip3p-nve-reference-1fs.json) and
[10 ps at 2 fs](tip3p-nve-reference-2fs.json). The in-step constraint guard
remained active, and all 501 scheduled energy samples were present. After
the documented cutoff-energy correction, the maximum sampled total-energy
deviations were 1.19 and 3.77 kJ/mol for the box, below the predeclared
5.70 kJ/mol screen. Raw maximum deviations were 2.10 and 4.50 kJ/mol.

At 11 force checkpoints per trajectory, independently constructed XML-based
OpenMM direct-Ewald forces and potential-energy changes met their comparison
limits. The largest force-component difference was below 0.00096 kJ/mol/nm
in either case. The cutoff shift is an analysis correction for energy jumps;
it did not change the forces or the trajectories.
An OpenMM two-particle cutoff-crossing control verified that the extracted
shift helper removes the energy jump, and [repeated analyses](tip3p-nve-shift-followup-1fs.json)
reproduced the previous maximum deviations exactly at both
[timesteps](tip3p-nve-shift-followup-2fs.json).

Each capture used one CPU thread and took about 136 seconds; peak host RSS was
under 190 MiB. The force-reference workers each took about 3 seconds. Inputs,
outputs, hashes, resources and the exact prospective limits are recorded in
the linked machine-readable results. Captures and executable are retained in
the ignored `dev_archive/generated/` directory.

These are two short, related, fixed-volume trajectories of one minimized
water box. The sampled energy screen does not prove long-time stability,
thermostat or pressure integration, correct NPT sampling, membrane behavior,
or suitability of a production timestep or backend. The separate
[pressure-coupled replay failures](TIP3P_TRAJECTORY_RESULT.md) remain open.
