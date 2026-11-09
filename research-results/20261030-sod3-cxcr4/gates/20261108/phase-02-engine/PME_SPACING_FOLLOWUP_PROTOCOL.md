# PME grid-spacing follow-up

After the candidate failed the 0.5 Å PME comparison, evaluate the same
neutral six-particle state and corrected research source at target grid
spacings 0.5, 0.35 and 0.25 Å, holding cutoff, alpha-selection accuracy,
order, reference, coordinates and charges fixed. Require the 0.5 Å result to
reproduce the previous numerical output within 1e-8 in the reported units.
Report energy, force and diagonal virial differences from the same converged
OpenMM direct-Ewald reference. The prospective convergence check passes only
if the maximum force and diagonal-virial errors decrease strictly with each
finer spacing and the 0.25 Å run meets the earlier energy, force and virial
bounds. Cap each process at 90 seconds and 2 GiB virtual address space;
record failures, commands, hashes and elapsed times. The finer settings are
diagnostics, not recommended production defaults. No original failure is
reclassified and one state does not establish general mesh convergence.
