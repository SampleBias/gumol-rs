# Cropped POPC pressure sensitivity to Ewald accuracy

**All three diagonal components passed the targeted accuracy comparison.**
The [protocol](POPC_PRESSURE_EWALD_CONVERGENCE_PROTOCOL.md) evaluated the
same regenerated post-constraint seed-13061 state using OpenMM Reference
direct Ewald at requested accuracies 1e-9 and 1e-10. Both used ±5e-6
molecular-centroid strain and independently recomputed baseline-aware cutoff
corrections with the alpha appropriate to each accuracy.

| Axis | Difference between reference pressures (bar) | Limit (bar) | Gumol versus 1e-10 (bar) |
| --- | ---: | ---: | ---: |
| X | 0.000314 | 0.0922 | 0.0146 |
| Y | 0.000010 | 0.1115 | 0.0146 |
| Z | 0.000348 | 0.1001 | 0.0175 |

All Gumol/reference comparisons and checks against the previous corrected
reference also passed. The three axes exercised 16, 12 and 18 cutoff pairs,
respectively. The [machine record](popc-pressure-ewald-convergence.json)
contains the individual energies, alpha values, corrections, pressures,
limits, hashes and resource measurements. Each axis worker ran in about
29–32 s on one CPU thread and remained within the 2 GiB and 120 s limits.

This narrows the Ewald-accuracy uncertainty for one static state and one
strain size. It does not establish general convergence across the related
states or other systems, independent Amber conversion, an equilibrated
membrane, WALP23, GPU execution or production-ensemble validity. Earlier
small-strain failures and the post-hoc cutoff-correction history remain
preserved.
