# Elongated-cell Ewald and post-scaling projection results

The two observed effects are now isolated for the tested cases, but neither
temporary candidate is ready to replace the supported implementation. The
Ewald candidate failed one prespecified improvement check. The projection
candidate restored bond lengths but failed matched GROMACS pressure and
trajectory checks. **Phase 2, membrane validation and production remain open.**
Reviewer selection remains deferred.

The [prospective protocol](ELONGATED_EWALD_PROJECTION_PROTOCOL.md) describes the
inputs and criteria. Both candidate source changes were built in temporary
trees and are retained as reviewable patches; no solver or capture default was
changed. The pressure and Ewald experiments are distinct and do not establish
that either effect caused the other.

## Elongated-cell Ewald

The existing parameter estimate uses the shortest box length for one scalar
reciprocal index limit. The candidate used the longest length while preserving
the same alpha, exclusions, cutoff and other calculation code. On the pinned
8,273-atom POPC snapshot:

| Nominal accuracy | Baseline kmax | Candidate kmax | Energy difference vs OpenMM, baseline → candidate (kJ/mol) | Force-component RMS difference, baseline → candidate (kJ/mol/nm) |
| --- | ---: | ---: | ---: | ---: |
| 1e-5 | 7 | 15 | −40.108 → 1.279 | 3.340 → 0.441 |
| 1e-7 | 11 | 27 | −60.768 → 0.0294 | 2.720 → 0.00557 |

The 1e-7 candidate met the specified tight energy and RMS bounds. At 1e-5,
the energy improved more than tenfold but the force RMS improved only about
7.6-fold, failing the prespecified tenfold criterion. The candidate is not a
general solution established by this snapshot. Candidate and OpenMM nominal
accuracy settings do not guarantee identical splitting parameters; both
engines also used the same Amber input. On this host candidate snapshot times
were 1.92 and 5.23 s versus 1.32 and 1.52 s for baseline, respectively; these
are not general benchmarks.

The separately specified **post-hoc** [reciprocal-vector audit](ewald-reciprocal-delta.json)
summed the 9,075 vectors added by the 1e-5 candidate using an independent NumPy
structure-factor calculation. It reproduced the measured 41.386455894 kJ/mol
energy change to 6.8×10⁻¹² kJ/mol and the force-component changes to
4.2×10⁻¹² kJ/mol/nm. Thus the changed reciprocal-vector set explains the
baseline-to-candidate difference for this snapshot; this does not prove either
calculation has converged. The full [comparison record](elongated-ewald-experiment.json)
retains the failed criterion, runtime, parameters and source/binary hashes.

## Projection and pressure feedback

Using fresh double-precision GROMACS 2024.5 references, two periodic
interacting-dimer cells, 1 and 2 fs timesteps, and 40 matched steps per case,
the unchanged arm passed the specified position, velocity, force, box and
pressure tolerances in all four cases. The temporary candidate projected
positions again after cell scaling while retaining the original pressure and
velocity-correction convention. It reduced the maximum relative C–H distance
error from 8.45×10⁻⁵–1.69×10⁻⁴ to below 8.5×10⁻¹⁵, but failed the matched
reference criteria in all four cases. The largest candidate/reference pressure
differences were 0.248–0.687 bar against the 0.005 bar limit. The GROMACS
saved frames themselves showed similar small post-scaling bond deviations to
the unchanged arm; this comparison concerns the recorded stage and does not
declare those deviations physically acceptable.

A separate [post-hoc pressure decomposition](postscale-pressure-decomposition.json)
found identical initial pressures and identical next-step boxes between arms.
At the next pressure calculation, the 0.227–0.662 bar maximum differences were
accounted for by the changed position-impulse contribution, with maximum
remaining tensor-component differences below 3×10⁻⁶ bar. This is a controlled
observation for the four dimer cases, not a derivation of a complete barostat
pressure convention. The full [matched-reference record](postscale-projection-experiment.json)
retains every failed comparison and input/binary hash.

The Python helper tests passed, including periodic bond geometry, a known
single reciprocal mode and failure detection; `cargo fmt --check` passed. The
candidate outputs were compared before restoring the ordinary example binaries
in `target/` and rebuilding the main binary from the unmodified repository
source. That binary no longer has the hash pinned by the earlier POPC record;
the earlier executable was not retained, so its full diagnostic verification
cannot currently be repeated. Copies of the new raw calculation outputs,
probe executables and reference GROMACS binary/library are retained locally in
`dev_archive/generated/elongated-ewald-projection-20261108/`, which is ignored
by Git. The remaining GROMACS runtime dependencies and original temporary
paths are not preserved by that copy; recorded hashes establish local integrity
only and do not guarantee the archived binaries will run elsewhere.

Next, specify independent axis-permuted and synthetic Ewald references and a
complete post-scaling impulse/velocity and pressure convention before testing a
new candidate. Do not start another membrane smoke run from these results.
