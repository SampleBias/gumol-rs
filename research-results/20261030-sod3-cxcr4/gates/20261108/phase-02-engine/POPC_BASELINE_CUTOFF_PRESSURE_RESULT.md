# Cutoff-corrected cropped POPC molecular pressures

**All nine targeted corrected pressure comparisons passed.** The
[follow-up protocol](POPC_BASELINE_CUTOFF_PRESSURE_PROTOCOL.md) compared
three diagonal components for each of the same three related cropped POPC
states. It used the current CPU Amber/PME molecular-pressure path and
OpenMM Reference direct-Ewald energies under molecular-centroid strains of
±1e-5 and ±5e-6. Ordinary pair cutoff discontinuities were accounted for
using their actual unstrained membership and analytic direct Ewald plus LJ
pair energies. The [machine record](popc-baseline-cutoff-pressure.json)
retains the input and binary hashes, energy corrections for each identified
pair, raw and corrected pressures, resources and all comparison results.

The largest Gumol/reference difference was **0.0175 bar** across the nine
components. The largest difference between the two corrected strain estimates
was **0.000775 bar**. All component-specific pressure and convergence
limits passed. The corrected seed-13061 results also agreed with the earlier
independent zero-crossing, smaller-strain reference within its limits.

The correction was essential: it changed a raw pressure estimate by as much
as **395.9 bar**. At the coarser strain the enumerator found 27–42 active
crossing pairs per axis/state; at the finer strain it found 12–24. An
independent [exhaustive enumeration audit](popc-cutoff-enumeration-audit.json)
on the regenerated seed-13061 state matched the optimized pair sets exactly
for all axes and both strain sizes, with no missing or extra pairs. Its scalar
pair-energy adjustments matched the optimized sums within the prescribed
limits. This audit covers one of the three related states.

The earlier [small-strain follow-up](POPC_RELATED_PRESSURE_FOLLOWUP_RESULT.md)
failed three component checks and remains preserved. The correction was
tested separately on synthetic inside- and outside-cutoff cases; its initial
outside-baseline bias and the stricter baseline-aware follow-up are also
recorded there. This POPC calculation was specified after those observations;
it is not an untouched confirmatory study.

These are static, strongly anisotropic configurations from one cropped
preparation, and both engines use the same Amber topology. The result does
not by itself establish Ewald-accuracy convergence for pressure. A subsequent
[one-state sensitivity check](POPC_PRESSURE_EWALD_CONVERGENCE_RESULT.md)
compared two requested Ewald accuracies and passed its targeted limits. These
results do not establish independent force-field conversion, membrane equilibration, long-time
sampling, GPU execution, WALP23 or a production ensemble. OpenMM workers
used one CPU thread and stayed under the 120 s and 2 GiB per-worker limits.
