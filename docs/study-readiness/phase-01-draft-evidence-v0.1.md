# Phase 1 draft evidence — v0.1

**Status: draft consistency checks only; scientific review not performed.**
The source manuscript was read for Methods 2.1–2.8 using `pdftotext`; it has
13 pages and SHA-256
`81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`.
The local file is in Downloads, outside the repository. The manuscript is a
proposal; expected results are not observed results.

The checked repository base was commit
`9ab8257e7c9287672f09821827102a3cc888aac4`, with a dirty working tree
containing the preceding document archive and new Phase 1 artifacts. The base
commit alone therefore does not identify the exact draft. These are historical
local hashes, not independent authentication; the study decision record was
later updated to link the v0.2 protocol, so its current hash may differ:

| Artifact | SHA-256 |
| --- | --- |
| [Working protocol v0.1](phase-01-working-protocol-v0.1.md) | `2b66cff14d774c22d9c98c6e354c96be7b754802b0643eb4c356f381f7ebf413` |
| [Criteria register v0.1](phase-01-criteria-register-v0.1.md) | `984777da48c726afe1b62ea0a5e2a1b29a48dcf59f15024543d715a0c66f4c8c` |
| [Planning matrix v0.1](study-matrix-v0.1.csv) | `80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0` |
| [Existing study decision record](../STUDY_DECISION_RECORD.md) | `4b35332730993677fee882d70f29df99413575db0cff8c50f658e0cdf630f104` |

A local Python consistency check read all 96 matrix rows, recomputed each
seed from the published recipe, checked positive range and 192 unique values,
and verified 16 pilot rows at 1 ns and 80 screening rows at 20 ns. This checks
planning arithmetic and seed labels; it does not show a simulator actually
uses them, demonstrate independent streams or validate statistical sampling.
The relative links in the 14 checked README, study decision and phase Markdown
files resolved. No simulations, tests of a scientific hypothesis, reviewer
acceptance or production runs were performed for this record.

Key external primary records supporting the working scope are linked in the
protocol: the human SOD3 2JLP deposit, the 8K3Z deposit, the R213G binding
study, the adipose-derived MSC R334X study and the independent-replica study.
These references support stated background or methodological caution; they do
not validate the proposed full models, thermal proxy or candidate ranking.
