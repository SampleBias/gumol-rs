# Charged-cell Ewald and PME development investigation

**Result: a research-only background correction passed targeted direct-Ewald
checks; the original PME comparison failed.** Neither solver change is in the
production tree, and Phase 2 remains open. The comparisons use synthetic,
unbonded six-particle systems, not study models.

## Direct Ewald and uniform background

In the [first prospective comparison](EWALD_CHARGE_VIRIAL_PROTOCOL.md), both
neutral controls passed energy, force and diagonal-virial limits against
independently configured OpenMM Reference. Both +0.5 e cases failed energy
and diagonal virial while forces passed. The [full original record](ewald-charge-virial.json)
retains each case and reference convergence. The observed excesses of
0.0196–0.0218 kJ/mol were close to the magnitude of the uniform-background
term for the respective cell and alpha; this is an investigation of a boundary
convention, not a claim that all nonneutral systems have a unique convention.

The [held-out hypothesis follow-up](EWALD_BACKGROUND_FOLLOWUP_PROTOCOL.md)
tested a different box, a cutoff-adjacent geometry, neutral and ±0.5 and ±1 e
charges. Energy and diagonal-virial residuals after applying the predicted
background term were at most `8.24e-5` and `5.74e-5 kJ/mol` respectively;
force and reference-convergence checks passed. Its [result](ewald-background-followup.json)
does not reverse the original failure. The first follow-up execution could not
serialize a NumPy boolean and did not produce a complete report; its
[incomplete output](ewald-background-followup-initial-incomplete.json.txt) is
retained. The boolean conversion was fixed before the recorded rerun.

An isolated candidate explicitly adds that term to direct-Ewald energy and its
isotropic virial, including the reciprocal interfaces used by the GPU path.
The [prespecified candidate comparison](EWALD_BACKGROUND_CANDIDATE_PROTOCOL.md)
passed all five neutral and charged cases in a further box against OpenMM:
maximum energy, force-component and diagonal-virial errors were `1.59e-4
kJ/mol`, `1.60e-4 kJ/mol/nm` and `1.06e-4 kJ/mol`, respectively. All four
charged uncorrected controls failed energy and virial checks. The
[result](ewald-background-candidate.json) and [research patch](ewald-background-candidate-experimental.patch)
record the evidence and implementation. The underlying revised reciprocal
rule is itself still experimental.

## PME and mesh sensitivity

The separately patched research PME implementation produced exactly the
expected energy and diagonal-virial shifts without changing forces in all
five tests. Nevertheless, the [0.5 Å, order-4 comparison](pme-background-candidate.json)
failed energy, force and virial limits for the corrected neutral and all four
charged cases. At neutral charge its maximum force error was
`0.307 kJ/mol/nm`. The [bounded spacing follow-up](pme-spacing-followup.json)
reproduced that result and found that 0.35 and 0.25 Å reduced the neutral
maximum force error to `0.103` and `0.0385 kJ/mol/nm`, respectively; the
0.25 Å force criterion still failed. These failures remain failures.

In the separate [order follow-up](pme-order-followup.json), order 6 and order
8 at 0.5 Å passed the same targeted energy, force and diagonal-virial limits
for neutral and ±1 e cases; the order-4 neutral force negative control failed.
The largest order-6 force error was `0.00466 kJ/mol/nm` and largest order-8
error was `0.000187 kJ/mol/nm`. The order probe replaces the imported solver
and these cases have no special pairs: it does not validate Amber PME
exclusions or imply an adequate order for realistic systems. The standard
Amber import path currently constructs order 4, so this probe is not a change
to the application's settings.

The first attempt to build the corrected PME executable reused a Cargo target
directory and produced a binary identical to the baseline. This was detected
before comparison. The reported candidate was built in a separate target;
the validator rejects identical binaries. The result does not depend on that
discarded build attempt.

## Device checks and retained materials

On the host NVIDIA GTX 1650 (4 GiB, driver 615.78.08), the device-required
direct-Ewald and PME candidate interface tests each passed one test covering
neutral and ±0.5 e systems. Both tests require CUDA initialization and a
device result, and compare CPU and device-combined energy, forces and full
virial; they are not independent physics references. PME reciprocal mesh work
remains on the CPU. Protocols are [Ewald](EWALD_BACKGROUND_GPU_PROTOCOL.md)
and [PME](PME_BACKGROUND_GPU_PROTOCOL.md). The commands, from each isolated
candidate source directory, were:

```text
cargo test --offline --release -p gumol --features gpu --test ewald_background_gpu_test --target-dir /tmp/gumol-phase2-charge-virial-target -- --nocapture
cargo test --offline --release -p gumol --features gpu,pme --test pme_background_gpu_test --target-dir /tmp/gumol-phase2-pme-corrected-target -- --nocapture
```

Test-source SHA-256 values are `e12aa0f24bb41826171837b9b3a3153d435b912741de3c6a15a05446ef9d9436`
for Ewald and `dc07e5775c0d5b6ffc62a7587d087e6bb1f88647ee1baed750fbfb55c2e81213`
for PME. Device-test executable hashes are
`5e906800394d310c0f534940b914188261c967d9472de8bdd046fea515e1d999`
and `d71604d16d868cfc93dbfb5d089f39f04d9efa5fc72cdfaaf620710b304a8f40`.
Exact candidate source copies and executables are retained under Git-ignored
`dev_archive/generated/ewald-charged-virial-20261108/`; result JSON records
the original temporary paths and hashes. They must be relocated or rebuilt
to rerun, and local hashes do not authenticate the binaries. Three comparator
helper tests passed, including malformed data and discrepancy controls.

Next, test mesh order and spacing across independent realistic systems,
special pairs, cell strains, actual study geometries and resource budgets;
validate the background convention and molecular virial for each selected
backend. Resolve pressure coupling and membrane behavior separately. No
scientific defaults, production code or acceptance gates were changed.
