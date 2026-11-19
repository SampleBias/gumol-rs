# Current-build water control: result — 16 November 2026

**Result: incomplete as a passing regression; 1 fs passed and 2 fs failed.**
The [prospective protocol](CURRENT_BUILD_WATER_CONTROL_20261116.md) compared
500-step trajectories from the retained historical executable and a
separately built current executable on the same water fixture. This is a
bounded regression, not an ensemble or membrane validation.

| Timestep | Outcome | Pressure proposals / accepted per run | Maximum constraint error, historical / current |
| --- | --- | --- | --- |
| 1 fs | Passed all frozen comparisons | 20 / 11 | `9.99971e-11` / `9.99951e-11` |
| 2 fs | Failed the step-500 position limit | 20 / 10 | `8.74951e-11` / `8.74949e-11` |

The first reported failure was a position component at 2 fs, step 500:
`-0.05383329182839962` versus `-0.05383329055345569 nm`, outside the
`1e-9 nm` absolute tolerance. The runner stopped its comparison at that
failure but retained both complete trajectories' outputs. A subsequent
descriptive inspection of all saved checkpoints found maximum differences:

| Timestep | Step | Position, nm | Force, kJ/mol/nm | Energy, kJ/mol | Box, nm |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 fs | 500 | `3.29e-12` | `3.33e-8` | `1.91e-9` | 0 |
| 2 fs | 400 | `6.83e-10` | `3.11e-6` | `5.99e-8` | 0 |
| 2 fs | 500 | `4.46e-9` | `3.72e-5` | `1.41e-6` | 0 |

The post-hoc force maximum at 2 fs also exceeds the frozen `1e-5 kJ/mol/nm`
limit. This inspection does not replace the original failed result. Both
histories were independently rechecked for all 500 steps and all 342 active
constraints. Matching accepted-trial totals do not prove that every trial
decision was identical. The failure's cause has not been established, and
the larger 2 fs discrepancy does not by itself prove a physical defect.

The result manifest is
`dev_archive/generated/phase2-recovery-20261110/current-build-water-control-20261116-v1/manifest.json`,
SHA-256 `caa52d53935e2372d5d52ad7fbad2019fab0342c47b4eb03c79ec11f77c63983`;
it records 28 output hashes. The two executable copies are retained under
`dev_archive/generated/phase2-recovery-20261110/current-build-water-control-binaries-20261116-v1/`:
historical SHA-256 `e370db3124d3f255aa92d57326b65da36eed93ea3d611e3c5a38ca3e02a5ca3f`,
current SHA-256 `1ada5504cf49c6d0ce41d5eeaf722cc5f3b5ccc3aef66b2adaad1925ed569498`.
They and the raw outputs are local ignored artifacts and need durable storage.
The current build used Rust 1.97.0 and Git HEAD `08d7ff3`; the prior
manifest identifies the older source commit, but this comparison alone does
not isolate source changes from compiler, build or runtime effects.

To reproduce the specified experiment with preserved inputs, use a fresh
output directory; the script requires the original binary at its recorded
path and a separately built current binary:

```bash
cargo build --offline --release -p gumol --features pme --example phase2_ensemble --target-dir /tmp/gumol-phase2-current-build-20261116
python3 scripts/phase2_current_build_water_control.py --current-binary /tmp/gumol-phase2-current-build-20261116/release/examples/phase2_ensemble --output /tmp/gumol-phase2-water-control-repeat
```

The original result remains failed regardless of any subsequent repeat. The
separate [same-binary protocol](WATER_SAME_BINARY_CONTROL_20261116.md) tests
one possible source of variability. Further controlled investigation and
selected-path ensemble comparisons remain necessary.
