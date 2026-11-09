# Related cropped POPC pressure follow-up

The seed-13061 static molecular-pressure comparison passed at strains 1e-7
and 5e-8. The prior audit found endpoint crossings at 1e-7 in seeds 13079 and
13093 but none at 1e-8. Preserve the first result and evaluate these two
related configurations with a separate validator and report.

Use exactly the prior CPU Gumol and OpenMM Reference physical settings,
reference accuracy, source, topology and numerical comparison criteria.
Use ±1e-8 and ±5e-9 molecular-centroid strains instead. Check each strained
endpoint against the unstrained state for ordinary active pair cutoff
crossings, including the synthetic double-crossing control. Any crossing,
nonfinite value, image-energy inconsistency or unconverged difference fails
the affected case; do not relax the prior pressure or convergence limits.
Compare all three components, retain exact energies, resource bounds and
hashes, and preserve all failures. Each worker is limited to one CPU thread,
2 GiB address space and 120 s wall time.

These states are related perturbations, and the smaller strains may amplify
floating-point cancellation. A passing or failing result does not settle
independent force-field conversion, pressure convergence in general,
equilibrated membrane sampling, GPU, WALP23 or production readiness.
