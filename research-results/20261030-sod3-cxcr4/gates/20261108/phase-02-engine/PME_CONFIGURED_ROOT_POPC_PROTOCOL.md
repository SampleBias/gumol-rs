# Repository Amber order-6 PME: related POPC reference check

After implementing an explicit interpolation-order override in the repository,
evaluate the repository's actual PME solver using `read_amber_with_pme_order`
with order 6, target 0.5 Å grid spacing, 10 Å cutoff and requested Ewald
accuracy 1e-5 on the same three 8,273-atom POPC snapshots used in the prior
experimental comparison. The repository's unmodified Ewald parameter rule
and charge convention remain in force; do not apply either research patch.
Pin the exact repository sources, binary, configuration, input files and
retained OpenMM Reference outputs. Verify that each fixture and 1e-9/1e-10
reference force array matches the earlier held-out report.

Compare energy and all force components to OpenMM Reference 1e-10 with the
same engineering limits `0.01+1e-5|Eref|` kJ/mol and `0.01+1e-4|Fref|`
kJ/mol/nm, and require the reference 1e-9 versus 1e-10 convergence checks.
Use a single CPU thread, a 90-second per-process limit and a 2 GiB virtual
address-space limit; record the selected alpha, failures, component counts,
elapsed time, per-process `wait4` RSS and output hashes. Every case must pass
for the protocol to pass. Store full outputs outside Git. Invalid inputs,
changed hashes, non-finite values and incomplete outputs fail.

These are related cropped static states using shared Amber inputs, not
independent membrane preparations, general force-field validation, an
ensemble test or a production-resource benchmark. The pressure virial is
not compared here. An order override does not validate a solver convention.
