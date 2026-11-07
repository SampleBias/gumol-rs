# Phase 1 criteria proposal evidence — v0.3

**Status: proposal for user decision; no scientific gate is claimed passed.**

The repository base was `9ab8257e7c9287672f09821827102a3cc888aac4` with a dirty working tree. Hashes below
identify local draft bytes, not an independently authenticated producer.

| Artifact | SHA-256 |
| --- | --- |
| [phase-01-criteria-proposal-v0.3.md](phase-01-criteria-proposal-v0.3.md) | `0bcb8dbd3025bf2fed55605da2a19f5b61a629c43720293f0d493d16261eafbf` |
| [check_phase_01_v03.py](check_phase_01_v03.py) | `cc890f51997cf7d9216b1d41ac3d4a74d080712109d8933d494385c2c67a29cf` |
| [phase-01-working-protocol-v0.2.md](phase-01-working-protocol-v0.2.md) | `aad51b2ffe3f837439e0fee2aa99ce7dd44a2ad88eb33e9fa35818d44fd66e07` |
| [study-matrix-v0.1.csv](study-matrix-v0.1.csv) | `80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0` |
| [check_phase_01.py](check_phase_01.py) | `9e3c8817f7a88f3c4d36ad9e413cee63bab644788f478b99b3474acfbb805419` |

`python3 docs/study-readiness/check_phase_01.py -v` passed four draft
matrix, frame-grid and statistical-arithmetic checks.
`python3 docs/study-readiness/check_phase_01_v03.py -v` passed four synthetic
checks for comparison-bound arithmetic, an area-per-lipid/t-interval example,
operational flag sequencing, bootstrap seeds and planned-cost arithmetic.
The t example uses the tabulated approximate critical value 2.776 for four
degrees of freedom ([NIST table](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3672.htm));
it does not independently implement or validate t p-values or confidence intervals.

The reference proposal records two published POPC area estimates at 303 K
and explicitly treats the 60–73 Å² band as a project screening choice, not
a published experimental confidence interval. The engine thresholds were
drafted after historical diagnostics were known and must not be applied
retroactively as if prespecified.

No new molecular dynamics, production sampling, scientific model test,
reference-energy comparison, pilot, GPU check, paid job or independent
review was performed. The proposal remains unapproved and all such evidence
gates remain open. See the [phase tracker](phase-01-protocol-and-decisions.md)
and the [v0.2 draft record](phase-01-draft-evidence-v0.2.md).
