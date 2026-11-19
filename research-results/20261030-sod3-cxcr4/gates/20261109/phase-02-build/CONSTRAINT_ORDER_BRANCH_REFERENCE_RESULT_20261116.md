# Constraint-order candidate: branched-system reference results

**Numerical comparisons passed; the synchronized pressure geometry guard
remains open at 2 fs.** The [prospective protocol](CONSTRAINT_ORDER_BRANCH_REFERENCE_20261116.md)
tested the isolated ordering candidate on an interacting five-atom branch,
crossing a periodic boundary, in two orthorhombic cells at 1 and 2 fs.

All four 2,000-step fixed-cell NVE cases passed every-step position, velocity,
force, energy, bond and drift limits against independently propagated OpenMM
Reference. Across the cases, the largest position difference was
`2.62e-10 nm`, force difference `1.69e-7 kJ/mol/nm`, and absolute bond error
`1.09e-11 nm`; the largest Gumol energy drift was `5.24e-6 kJ/mol`. This is
a synthetic fixed-cell CPU test, not an ensemble or membrane result.

All four 100-step synchronized pressure comparisons passed their original
GROMACS position, velocity, force, cell and pressure limits and sensitivity
checks. The largest pressure-component difference was `8.86e-5 bar` against
`0.005 bar`. The reference was GROMACS 2024.5 double precision; its recovered
binary and library matched the prior result's exact hashes.
The existing independent NVE comparator's two tests and GROMACS settings
comparator's three tests also passed, including non-finite and wrong-setting
rejection.

However, the largest sampled relative C–H distance errors were `8.43e-5`
at 1 fs and `1.690e-4` at 2 fs. Both GROMACS and Gumol exhibited similar
errors. Thus the 2 fs cases **fail the separate `1e-4` saved-geometry guard**,
as in the earlier result. A matching reference does not turn this into a
geometry pass. The tested synchronized pressure path is distinct from the
experimental molecular-Monte-Carlo membrane route, which has its own gates.

The full machine result is
`dev_archive/generated/phase2-recovery-20261110/constraint-order-branch-reference-20261116-v1/manifest.json`,
SHA-256 `ce8efc0fb9e98202de7d85581918014aeb40e3cafe7264c924879da3a9e284b7`.
Its 66 hashed output files, inputs, reference version, all cases, warnings and
failure information are retained locally; the wrapper exits nonzero because
the geometry guard remains open. The files are ignored local artifacts and
need durable storage. No claim is made for thermostat integration, long
pressure-coupled sampling, membrane physics, GPU or production readiness.

After the run, three broken relative links in the protocol were corrected;
its test settings and criteria were not changed. The [original protocol bytes](constraint-order-branch-reference-protocol-original.md.txt)
used by the run are retained with SHA-256
`dbafa4348909156f084142e258fb39ffb03fa623f62862025459aa16ae61d0c8`,
which is the protocol hash in the original machine manifest.
