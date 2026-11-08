# Reciprocal cutoff and precision-aware water: research result

**Decision: retain as research, not a production correction.** A proposed
rule passed the prospective small-charge comparisons, but failed the
supplementary POPC force check at nominal default accuracy. A separate
high-precision water calculation passed the specified two-step comparisons.
Neither result validates pressure coupling, membrane behavior or study runs.
The engine's scientific defaults and production code were not changed.

## Proposed reciprocal rule

The [prospective protocol](RECIPROCAL_RULE_WATER_PRECISION_PROTOCOL.md) tests
a symmetric reciprocal cube with a spherical mask, longest orthorhombic cell
axis `Lmax`, finite `0 < ε < 1`, and

```text
α = max(existing α, sqrt(−ln ε) / cutoff)
kmax ≥ ceil(α Lmax sqrt(−ln ε) / π) + 2
```

The experimental implementation also retains its existing longest-axis
estimate and rejects `kmax > 96`. It is a heuristic, not a proof of error
for arbitrary systems. It is implemented only as an
[isolated diagnostic patch](reciprocal-rule-experimental.patch). The 96-index
limit caps an index, not total time or memory; exceeding it currently panics
in the diagnostic, which is not suitable production error handling.

All 72 prospective six-charge cases passed at 1e-5 and 1e-7, including six
axis orientations, three new orthorhombic shapes and two configurations with
particles on both sides of the 10 Å cutoff. The earlier symmetric-only
control failed all 36 cases at 1e-5 and 18 of 36 at 1e-7. The candidate's
largest 1e-5 energy error was `5.50e-4 kJ/mol`, and its largest force
component error was `2.49e-3 kJ/mol/nm`, compared with OpenMM CPU direct
Ewald at 1e-10. Independent NumPy sums using 64 and 80 reciprocal indices
converged within `1.32e-10 kJ/mol` and `1.17e-10 kJ/mol/nm`. These are the
specified small-system bounds, not an accuracy guarantee for other systems.
See the [pinned result](reciprocal-rule-heldout.json) and
[validator](../../../validate_reciprocal_rule.py).

On the previously used 8,273-atom POPC state, the supplementary
[static protocol](RECIPROCAL_RULE_POPC_CONTROL_PROTOCOL.md) produced a
[failure](reciprocal-rule-popc-control.json): against OpenMM CPU at 1e-9,
76 force components exceeded the declared bound at candidate accuracy 1e-5,
and 11 exceeded it at 1e-7. Energy passed for both. The elapsed candidate
times on this machine were 7.9 and 18.3 seconds, respectively, for this one
state; these are not general throughput or memory estimates.

The post-hoc [precision audit](reciprocal-rule-popc-precision.json) found that
OpenMM CPU and Reference themselves differed beyond the force bound on this
state. Against OpenMM Reference, the candidate still failed 45 components at
1e-5 but passed at 1e-7. The subsequent
[Reference convergence check](reciprocal-rule-popc-convergence.json) found
that Reference 1e-9 and 1e-10 differed by at most `4.47e-6 kJ/mol/nm` per
force component; candidate results against 1e-10 remained 45 failures at
1e-5 and zero at 1e-7. The original CPU-based failure remains a failure;
the Reference comparison is follow-up evidence, not a prospective pass.
The two platforms and tolerances share OpenMM's implementation and input.
This fixed state does not establish import independence, pressure accuracy,
membrane behavior, or production readiness.

Diagnostic input rejection passed for zero, negative, unit and NaN accuracy
and the oversized reciprocal index after correcting the oversized Amber
fixture. The [original attempt](reciprocal-rule-bounds.json) failed because
`1000.0000000` overflowed the fixed-width Amber box field and caused a
parser rejection before the intended check; the
[corrected attempt](reciprocal-rule-bounds-corrected.json) used 900 Å and
exercised the intended rejection. Neither is a production safety guarantee.

## Precision-aware water reference

An independent 70-digit Decimal Newton/KKT position projection and dense
velocity projection were compared with both branches of the earlier two-step
water calculation. Eight cases used the original binary64 bond targets for
the NumPy mass-metric branch; the other eight used explicitly binary32-rounded
targets when comparing with the earlier OpenMM branch. The reconstructed
starting state, forces and proposed pressure ledger were matched. All position,
velocity, impulse, moment, pressure, constraint and momentum checks passed;
70- and 90-digit runs agreed to better than `1.46e-64` in their respective
numerical units. The [full result](decimal-water-fullstep-reference.json)
records the limits, per-step differences and hashes; the
[solver](../../../decimal_water_fullstep_reference.py) is separate from
the earlier NumPy and OpenMM projections.

These two target policies are distinct. Agreement with rounded targets does
not reverse the earlier predeclared failure against original targets, or
prove why OpenMM produced its observed distances. The calculations share the
proposed pressure formula; their agreement checks its arithmetic and timing,
not whether the convention yields physically correct pressure or sampling.

## Verification and retained evidence

- The new diagnostic unit tests and the earlier symmetric and axis tests
  each passed four cases. Root Ewald tests passed 42/42. The isolated
  candidate passed 39/42: the old exact molecular-energy expectation and two
  assertions of the prior alpha choice failed. These failures are not
  rewritten as passes. The first candidate test attempt also had 18 missing
  fixture failures caused by an incorrect copy path; its log and the corrected
  run are both retained.
- `cargo fmt --check` and `git diff --check` passed; rustfmt emitted warnings
  about repository configuration options on this toolchain.
- Raw fixtures, diagnostic binaries, candidate source, reference force arrays
  and test/build logs are retained in the git-ignored
  `dev_archive/generated/reciprocal-rule-water-precision-20261108/` directory.
  JSON hashes use their original temporary paths; relocate or regenerate them
  before rerunning. The OpenMM 8.6.1 development runtime and NumPy 2.5.4
  require the separately retained Python environment under
  `dev_archive/generated/ewald-axis-convention-20261108/python-environment/`
  and its interpreter/native-library dependencies.

The next investigation should separate real-space truncation and reciprocal
cutoff effects for default-accuracy POPC, establish independent reference
precision and performance/resource budgets on additional unseen states, and
resolve the candidate's regression tests. Longer interacting pressure
trajectories should wait until the electrostatic and full-step pressure
references are sufficiently controlled. Reviewer selection remains deferred.
