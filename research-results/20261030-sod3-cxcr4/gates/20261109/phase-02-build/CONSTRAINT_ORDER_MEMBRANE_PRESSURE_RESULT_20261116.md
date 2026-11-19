# Constraint-order candidate: full-membrane pressure results

**The bounded POPC and WALP force-route pressure comparisons passed.** The
[prospective protocol](CONSTRAINT_ORDER_MEMBRANE_PRESSURE_20261116.md)
tested one previously saved state per system with the isolated candidate and
independent OpenMM Reference finite-strain evaluations at two grids and two
strain sizes. It explicitly applied the pre-existing analytic dispersion
convention correction and retained the unadjusted values in the machine
record. These related states do not establish membrane equilibrium or NPT
ensemble validity.

All native force components and reference mesh-convergence force components
passed their existing absolute-plus-relative bounds. All three pressure axes
per system passed the original numerical and reference-convergence bounds.
The largest adjusted pressure error was `0.01755 bar` against its
`0.11182 bar` limit; the largest strain difference was `0.000416 bar` and
the largest mesh difference `0.000337 bar`. The maximum relative constraint
geometry errors were `1.0000e-10` for POPC and WALP. An additional validator
checked that each reference contained exactly three axes and both declared
finite strain results, with correctly shaped finite force arrays.

The complete local result is
`dev_archive/generated/phase2-recovery-20261110/constraint-order-membrane-pressure-20261116-v1/manifest.json`,
SHA-256 `352f7bd9aa0e89dec6d2d1eee7764318f3e0380d6aa48e0d6df75bf36a142941`;
all 24 listed output hashes were rechecked. The copied candidate executable is
`dev_archive/generated/phase2-recovery-20261110/current-build-water-control-binaries-20261116-v1/phase2_membrane_pressure`,
SHA-256 `7bba701361446a6fa4bd308aea0a8ebc9e4da12376905d0eefcf0102e21e9982`.
These artifacts are local and ignored; durable backup remains open. The
existing pressure-analysis tests and the added completeness-validator tests
passed, including rejection of missing axes/strains and non-finite values.
