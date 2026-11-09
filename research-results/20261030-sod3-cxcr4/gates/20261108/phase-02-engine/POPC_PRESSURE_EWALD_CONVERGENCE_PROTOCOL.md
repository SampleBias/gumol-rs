# Ewald-accuracy convergence of cropped POPC molecular pressure

The cutoff-corrected pressure comparison passed on three related states,
but used only one OpenMM Ewald accuracy for pressure. On regenerated seed
13061, evaluate the same exact post-setup state at OpenMM Reference direct
Ewald requested accuracies 1e-9 and 1e-10. Use the same ±5e-6 molecular
centroid strains, 1 nm cutoff, periodic exceptions, no switching or
dispersion correction, baseline-aware ordinary-pair cutoff accounting,
group/periodic-image checks, CPU Gumol order-6 PME settings and limits as
the preceding corrected comparison.

For each axis, compute both OpenMM pressures from the same saved positions,
velocities and box. Recompute each cutoff correction with the Ewald alpha
appropriate to its own requested accuracy. Require the two reference
pressures to agree within `0.05 + 5e-5*|P_1e-10|` bar and the Gumol pressure
to agree with the 1e-10 result within `0.1 + 1e-4*|P_1e-10|` bar. Require
at least one active cutoff crossing per axis and verify the 1e-10 value
against the earlier corrected calculation within the latter limit. Record
each energy, correction, pressure, comparison, version, input and binary
hash; bound each single-threaded CPU worker to 2 GiB and 120 s. Preserve all
prior results and failures.

This is an accuracy sensitivity test on one reused static configuration,
not proof of general Ewald convergence, independent force-field conversion,
membrane equilibration, GPU or a production ensemble.
