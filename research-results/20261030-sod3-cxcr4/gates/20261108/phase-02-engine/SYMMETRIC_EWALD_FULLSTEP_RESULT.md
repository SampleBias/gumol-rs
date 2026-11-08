# Symmetric Ewald and full-step pressure reference results

The isolated symmetric Ewald trial removed the measured axis dependence on the
held-out synthetic cases, but **failed the prespecified default-accuracy
checks**. The independent full-step construction passed all dimer cases and
failed the original rigid-water bond-length check in all water cases. Neither
result authorizes a change to Gumol's solver or barostat defaults. Phase 2,
membrane benchmarks and study production remain open; reviewer selection is
deferred.

The [prospective protocol](SYMMETRIC_EWALD_FULLSTEP_PROTOCOL.md) fixes the
fixtures, reference comparisons and limits. Research source changes were
confined to an isolated tree and are retained as a reviewable patch; no new
membrane simulation was run.

## Held-out symmetric Ewald

Two new orthorhombic cells, two four-charge configurations, six axis
permutations and two nominal accuracies produced 48 cases. The independent
NumPy real/reciprocal sums converged between index limits 48 and 56 to within
1.8×10⁻¹³ kJ/mol and 2.9×10⁻¹³ kJ/mol/nm, and all 48 agreed with the
separately constructed OpenMM reference under the specified bounds.

| Arm | Nominal accuracy | Cases failing OpenMM bounds | Maximum axis energy difference (kJ/mol) | Maximum rotated-back force difference (kJ/mol/nm) |
| --- | ---: | ---: | ---: | ---: |
| Existing | 1e-5 | 24 / 24 | 7.734 | 7.233 |
| Symmetric trial | 1e-5 | 24 / 24 | 1.1×10⁻¹² | 1.1×10⁻¹² |
| Existing | 1e-7 | 24 / 24 | 4.301 | 10.632 |
| Symmetric trial | 1e-7 | 0 / 24 | 3.1×10⁻¹² | 3.0×10⁻¹² |

The symmetric trial used the longest-axis index estimate and a closed cube of
reciprocal indices, with the existing spherical mask. Its 1e-5 maximum energy
and force-component errors versus OpenMM were 0.694 kJ/mol and 0.706
kJ/mol/nm; the 1e-7 maxima were 0.00139 kJ/mol and 0.00145 kJ/mol/nm. All
trial permutation checks passed, but this does not compensate for the failed
default-accuracy comparisons. The full [held-out record](symmetric-ewald-heldout.json)
retains the per-case results and hashes.

A separate **post-hoc** [fixed-alpha convergence audit](symmetric-ewald-convergence.json)
reproduced the candidate's finite sums and showed that adding more symmetric
reciprocal vectors reduced the error in all four unpermuted 1e-5 cases. At the
largest tested bounds all four met the original comparison limits. This
supports insufficient reciprocal range as the tested source of the remaining
error; it does not define a general error estimator or retroactively pass the
candidate.

With the missing test fixtures restored to the temporary source tree, 41 of 42
existing Ewald core tests passed. One exact molecular-energy golden assertion
failed because the candidate produced a different finite sum; the unchanged
baseline passed that exact assertion. The [test audit](symmetric-ewald-core-test-audit.json)
also records the initial incomplete run, in which missing fixture files caused
18 additional failures. The golden value was not changed. This result alone
does not establish which finite sum is physically correct. All 42 corresponding
Ewald core tests passed against the unchanged repository implementation.

## Full-step pressure and impulse reference

An independent NumPy construction implements the previously documented
research convention using closed-form dimer position projection, mass-weighted
rigid-water projection and a dense velocity-constraint solve. The comparison
used OpenMM Reference-platform position and velocity projections at matching
stages, balanced nonzero synthetic forces, nonzero velocities, two cells,
1 and 2 fs, zero and nonzero compressibility, periodic-image crossings and
two consecutive steps per case. It records A/D/S/B impulses, their stage
moments, physical and kinetic virials, pressure and the lagged cell scale.

All eight dimer cases met the prespecified checks. All eight water cases failed
the original 1e-9 nm bond-distance bound: the largest OpenMM water error was
1.178×10⁻⁹ nm. Across all cases, final position differences were at most
5.56×10⁻¹⁰ nm and pressure-tensor differences at most 1.03×10⁻⁸ bar, within
their respective limits. The original [full-step record](fullstep-pressure-reference.json)
retains the failed bond checks and complete stage data.

The separate **post-hoc** [water precision audit](water-constraint-precision.json)
found that the Reference-platform output lengths match binary32-rounded targets
within 3.1×10⁻¹⁶ nm, even though the `System` API reports the original binary64
parameters. This is a numerical fingerprint, not proof of the internal cause;
the original failure and threshold remain unchanged.

Additional post-hoc audits checked [intermediate stage alignment](fullstep-stage-alignment.json),
[reconstruction of all four impulses](fullstep-impulse-reconstruction.json), and
[finite-strain physical-virial work, pressure and feedback reconstruction](fullstep-physical-virial-audit.json).
These checks passed. The largest individual stage-moment difference was
6.27×10⁻⁵ kJ/mol while the largest combined difference was 3.41×10⁻⁸ kJ/mol;
small final pressure differences therefore include cancellation and should not
be read as proof that every stage is identical. OpenMM independently checks
the projections; both branches use the proposed pressure-ledger definition.
Consequently this is a reference **for that specified discrete convention**,
not independent proof of a physically correct pressure estimator or ensemble.

The four new numerical unit tests passed, including a finite-difference Ewald
force check, a mass-metric stationarity check for water, dense velocity
projection and full-step momentum/lag identities. Exact trial binaries,
source tree, held-out fixtures and test logs are retained locally under the
Git-ignored `dev_archive/generated/symmetric-ewald-fullstep-20261108/`; the
copied OpenMM/NumPy environment from the prior investigation remains under
`dev_archive/generated/ewald-axis-convention-20261108/` and still depends on
the system interpreter and native libraries. Hashes provide integrity checks,
not authentication or portable reproducibility.

Next, design and prospectively test a reciprocal cutoff/error rule that meets
the default-accuracy bounds across held-out shapes and charge patterns. In
parallel, establish a precision-aware independent water reference and assess
longer, interacting trajectories and pressure timing before implementing the
proposed coupling convention.
