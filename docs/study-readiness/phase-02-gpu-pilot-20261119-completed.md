# POPC GPU pilot: completed scoped checks, 19 November 2026

Hugging Face job `6aff3e02efaf5e14f4b1d667` completed the 1,000-step moving
POPC engineering pilot using four Rayon CPU threads and one RTX PRO 6000. The
job was created at 18:20:50 UTC and finished at 18:50:01 UTC, about 29 minutes
11 seconds under its one-hour provider timeout. The pinned input bundle SHA-256
was `54a1a2692a3c80dca931486bf28c0a0dfa96cc412622670f4b9d96565e9dba3e`.
The GPU was an NVIDIA RTX PRO 6000 Blackwell Server Edition, driver 620.70.06,
with compute capability 12.0 and NVRTC 12.9. Peak sampled device-wide memory
was 815 MiB; sampling does not establish per-process peak memory.

This is a scoped one-picosecond engineering result. It is not evidence that
the membrane is equilibrated, that physical observables are converged, or that
Phase 2 as a whole is accepted. Actual account charges must be checked in
Hugging Face billing.

## Checks

- The two segments completed 500 steps each, with 1,000 consecutive recorded
  constraint steps. Each had 25,856 constraints; the largest reported relative
  error was `9.999999e-11`, below the `1e-4` limit. All 250 scheduled pressure
  proposals were recorded: 221 accepted and 29 rejected.
- Both pair and Coulomb device-force counters increased on every recorded step,
  with zero reported fallbacks and device errors. The shared counters reached
  610 after the first segment and 1,223 after the second; both reached 1,234
  after the eight-step replay. These counters do not imply that reciprocal PME,
  bonded forces or all energy calculations ran on the GPU.
- At the same saved initial and final geometries, every CPU/GPU force component
  passed the specified limits. Maximum absolute differences were `1.314e-7`
  and `1.518e-7 kJ/mol/nm`, respectively.
- The independently assembled OpenMM 8.6.1 Reference calculation passed the
  initial and final shared-energy comparisons and the two-grid convergence
  checks. Fine-grid energy differences were 0.2501 and 0.2504 kJ/mol against
  limits of 3.1401 and 3.1239 kJ/mol. Gumol's compared energy is its shared
  CPU energy, not a separate GPU energy computation. Repeating the reference
  locally passed and reproduced the cloud fine-grid energies within `5e-10`
  kJ/mol.
- The eight replayed steps matched the corresponding continuation records:
  position, velocity and box differences were zero in the captured values;
  the thermostat random state, barostat state and counters matched exactly.
  Both scheduled replay proposal decisions matched. This is a short replay,
  not a long-run restart or ensemble validation.

The 1,000 propagation timings summed to 1,273.34 seconds, with mean 1.273
seconds per step. The 250 pressure-proposal steps averaged 3.816 seconds;
the other 750 steps averaged 0.426 seconds. The whole native pilot process,
including initialization, checkpoints and replay, took 1,312.76 seconds;
the separate cloud reference check took 16.60 seconds. The job's total elapsed
time also includes image startup and setup. These are measurements from one
short run, not sustained production throughput or a guarantee for other
hardware or inputs.

The local re-audit verified all 40 watchdog-listed files and all 34 pilot-listed
files after download. It reran the capture and segment-boundary checks using a
locally built checkpoint inspector. The original cloud inspector and the local
inspector were built separately and have different binary identities.
Private output and local audit files are retained under
`dev_archive/generated/phase2-hf-pressure-pilot-20261119-v2/`; they are ignored
by Git and are not a durable independent archive. Key SHA-256 digests are:

| Artifact | SHA-256 |
| --- | --- |
| Watchdog result | `d144cb4f912725992e87a665b613c570cba0fd701794ad94a02df611d0caa038` |
| Pilot result | `d05a19a28fefc3a9d562b2e84cd9a59543c6efd3524403e7fba734a3df60c008` |
| Local post-run audit | `b82a988d428dd28b6e864c873443142a0d3d2ae1b0d7cd3912a41b849346ddf8` |
| Local energy reference | `18bbd3bc2d10908259a4e18fe7b3fbc6327a81fc55da11206852827d602d2e22` |

The preceding one-thread attempt and its retained failure are documented in
[the partial result](phase-02-gpu-pilot-20261119.md). The automated VERS checks
passed for the exact source bundle used by the completed job, but VERS overall
remained blocked on independent review provenance. This result does not supply
the missing independent review or the broader Phase 2 scientific evidence.
