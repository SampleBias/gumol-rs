# Coupled-constraint pressure investigation

**Outcome: the prospective trajectory comparison failed and is incomplete.**
The [protocol](COUPLED_CONSTRAINT_PRESSURE_PROTOCOL.md) compared a dense
mass-metric KKT projection with OpenMM Reference 8.6.1.dev-b399af4 in an
experimental full-step sequence. It covered a chain and a branched topology,
each with three coupled bonds, and was to run 20 steps for both 1 and 2 fs,
two cells, and fixed and scaled cells. Bond targets were rounded to float32
to match the existing OpenMM reference convention. Both branches used the
same proposed pressure ledger; agreement would not independently validate
that ledger.

The [original report](coupled-constraint-pressure.json) retains the failure
and its partial cases. Only the two 1 fs fixed-cell chain cases met all
comparison limits for 20 steps. The other six chain cases ran 20 steps but
failed one or more limits. The first branched case stopped during its second
step with `ValueError: invalid pressure`; the remaining seven branched cases
were not run. In the first branched step, the reported largest velocity
difference was approximately 7.33e42 nm/ps, and the OpenMM projected bond
error was approximately 3.6 nm. These are a failed comparison, not evidence
of a production Gumol integration failure.

## Isolated projection follow-up

The separately specified [follow-up protocol](COUPLED_PROJECTION_FOLLOWUP_PROTOCOL.md)
reused the branched geometry and gave each of four projection stages the same
dense input, preventing errors from earlier OpenMM stages contaminating the
next stage. It compared dense binary64 KKT solutions with independently
implemented Decimal KKT solutions at 60 and 80 digits. The
[follow-up report](coupled-projection-followup.json) records the detailed
results, input hashes, environment and thresholds.

- All 12 arithmetic comparisons passed; the largest binary64-to-Decimal
  difference was 2.23e-16 in the respective position or velocity units. The
  two Decimal precisions agreed to better than 5.9e-60.
- For the original masses `(12, 1, 14, 16)` Da, OpenMM Reference failed all
  four isolated stage comparisons and had large constraint residuals. For
  `(1, 12, 14, 16)` and `(12, 12, 12, 12)` Da, all four OpenMM stage checks
  passed for each mass set. This localizes the observed failure to the
  projection/reference setup for that light-center case, but does not
  establish the underlying implementation cause.
- Omitting post-scale position projection produced a bond error of about
  1.04e-5 nm in each mass case, satisfying the stated negative control.

The subsequent [ordering probe](coupled-reference-order.json), specified in
its [protocol](COUPLED_REFERENCE_ORDER_PROTOCOL.md), tested all six bond
insertion orders on both available OpenMM Reference and CPU platforms using
the same light-center inputs. Both the first velocity and drift-position
stages failed for every order and platform, with radial residuals near
272.55 nm²/ps and bond residuals near 0.0958 nm respectively. This result
does not identify the implementation cause or validate the pressure ledger.

The stage calculation checks agreement with the prescribed mass-metric
projection; different constraint algorithms need not produce identical
position corrections merely because they satisfy the same bond lengths.
The follow-up does not explain every chain mismatch or establish the physical
pressure ledger. It does not replace the failed 20-step comparison, validate
production pressure/barostat timing or thermostat integration, or establish
any membrane or production ensemble.

Verification: four targeted Python unit tests passed, covering coupled bond
and momentum constraints, high-precision projection, impulse mismatch
detection and rejection of a non-finite reference. The two validators and
their tests passed Python compilation. The reference environment was the
existing research environment, with BLAS and OpenMP restricted to one thread.
