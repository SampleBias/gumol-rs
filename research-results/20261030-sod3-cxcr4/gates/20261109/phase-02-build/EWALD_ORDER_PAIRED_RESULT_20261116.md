# Constraint-order and Ewald paired timing result

The [prospective eight-step protocol](EWALD_ORDER_PAIRED_PROTOCOL_20261116.md)
completed for both membranes. All eight constraint histories, decisions and
final energy, temperature and volume comparisons passed their preset limits.
The first preflight rejected the isolated optimization checkout because it
contained an older integrator; no timing was run from that checkout. Its
engine sources were synchronized with the current constraint-order candidate,
the Ewald patch was restored as the sole Rust source difference, and it was
rebuilt before the recorded runs.

| System | Baseline loop seconds | Candidate loop seconds | Baseline / candidate mean |
| --- | --- | --- | ---: |
| POPC | 62.137, 64.830 | 52.772, 53.802 | 1.191 |
| WALP/POPC | 71.040, 57.505 | 49.016, 50.863 | 1.287 |

The runs were sequential on the local i7-6700 CPU with one worker, 1 fs steps,
two pressure proposals and a final energy sample. The one-minute machine load
at case start ranged from 1.35 to 4.25; the machine was not isolated. The
individual WALP baseline observations varied substantially. The short paired
ratios are observations, not a sustained speedup, independent force reference,
long-run stability test or production throughput. No optimization was promoted.

The local ignored result manifest is
`dev_archive/generated/phase2-recovery-20261110/ewald-order-paired-benchmark-20261116-v1/manifest.json`,
SHA-256 `016052863958e3da919a63c81e0a5829de9cdf7caba528356812919d47e75daf`.
It records all case times, process times, loads, input/source and executable
hashes, checks and output hashes. Longer minimally contended, independently
validated moving NPT comparisons, checkpoints, target GPU behavior and actual
resource costs remain open.
