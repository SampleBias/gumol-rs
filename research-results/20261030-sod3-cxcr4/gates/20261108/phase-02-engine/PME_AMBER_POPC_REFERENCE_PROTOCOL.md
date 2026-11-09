# Experimental Amber PME: related POPC static reference check

After the order-6 Amber special-pair comparison passes, test the same
isolated candidate at 10 Å cutoff, 0.5 Å target spacing and requested
accuracy 1e-5 on the three retained 8,273-atom POPC/water perturbations
13061, 13079 and 13093. Each configuration is a small rigid-residue
perturbation of the same previously investigated cropped snapshot; these are
related reused states, not independent membrane preparations. Match and
verify input and reference force-array hashes against
`ewald-revised-heldout.json` before calculating. Use its OpenMM Reference
1e-10 energies and forces, and require the retained 1e-9 versus 1e-10
reference energies and force arrays to pass the same convergence bounds.

Compare total energy and every force component against OpenMM using
`0.01+1e-5|Eref|` kJ/mol and `0.01+1e-4|Fref|` kJ/mol/nm. An invalid or
non-finite output, changed input or reference hash, missing atom, timeout or
failed reference-convergence check fails the case. Run one CPU thread with a
90-second wall-clock and 2 GiB virtual-address-space limit per diagnostic
process; record per-process elapsed time, Linux wait4 peak RSS, exit status,
parameters, numerical differences, output hashes, source and binary pins.
The result passes only if all three cases pass. Preserve the full diagnostic
outputs outside Git and record their hashes.

Both paths consume the same Amber input, and the crop has artificial seams;
this tests neither independent force-field conversion nor membrane physics.
Do not infer virial, constrained pressure, PME/GPU behavior, ensemble
sampling or a production setting from this static comparison. The numeric
limits and runtime cap are engineering checks, not scientific acceptance or
production resource guarantees.
