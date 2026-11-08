# Supplemental static POPC control

After seeing the synthetic results, test the unchanged experimental candidate
on the previously used 8,273-atom POPC fixture. This is a retrospective input,
not a held-out membrane benchmark. Use the existing Amber fixture, periodic
exceptions, 1 nm real-space cutoff, no dispersion correction, and OpenMM CPU
direct Ewald at 1e-9 as reference. Test candidate accuracies 1e-5 and 1e-7.
For each, apply the same preexisting componentwise force and total-energy
limits as the six-charge experiment. Preserve the full errors, output hashes,
execution time, input pins and any failure; do not change the candidate or
acceptance bounds in response. Limit each process to 180 seconds. This tests
one fixed state, not pressure, dynamics, import independence or membrane physics.
