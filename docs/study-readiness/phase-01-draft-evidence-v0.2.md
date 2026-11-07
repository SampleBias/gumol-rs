# Phase 1 draft evidence — v0.2

**Status: draft and local checks only; independent scientific reviews remain open.**

The repository base was `9ab8257e7c9287672f09821827102a3cc888aac4` with a dirty working tree. These hashes
identify local draft bytes, not an independently authenticated producer.
The manuscript source remains the 13-page `Scimed_Gumol.pdf`, SHA-256
`81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`.

| Artifact | SHA-256 |
| --- | --- |
| [phase-01-working-protocol-v0.2.md](phase-01-working-protocol-v0.2.md) | `aad51b2ffe3f837439e0fee2aa99ce7dd44a2ad88eb33e9fa35818d44fd66e07` |
| [phase-01-criteria-register-v0.2.md](phase-01-criteria-register-v0.2.md) | `bb277656ed34c8044b22b31912fbe58d43e2ef59aab78747f6cdbda77fcac101` |
| [phase-01-review-packet-v0.2.md](phase-01-review-packet-v0.2.md) | `884b614e9a3d94ec84d22ff47c4b34e78892b7595a8284119ef45c2c75c7448e` |
| [phase-01-change-control-v0.2.md](phase-01-change-control-v0.2.md) | `9e1eb9a02b70b29e9b87e2d5cc44c1952daad46260b73c790ce6bc876aee5ecf` |
| [study-matrix-v0.1.csv](study-matrix-v0.1.csv) | `80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0` |
| [check_phase_01.py](check_phase_01.py) | `9e3c8817f7a88f3c4d36ad9e413cee63bab644788f478b99b3474acfbb805419` |

Ran `python3 docs/study-readiness/check_phase_01.py -v`: four synthetic
checks passed. They cover all 96 planned matrix rows and their 192 seed
values, the 10 ps rational frame grid and half-open blocks, one hand-checkable
four-group contrast/variance/degrees-of-freedom example, and Holm adjustment
for two examples. These checks do not independently validate t-distribution
p-values or intervals, backend seed handling, real trajectories, physical
thresholds, sampling, statistical suitability or any scientific model.

The 19 Markdown files checked at draft time had no missing relative paths.
The v0.2 comparison limits are **proposals** made after reading historical
diagnostics; no new comparison or pilot was run and no independent reviewer
has accepted them. The [v0.1 record](phase-01-draft-evidence-v0.1.md)
remains historical. A change after this record requires updated evidence
and the [change-control procedure](phase-01-change-control-v0.2.md).
