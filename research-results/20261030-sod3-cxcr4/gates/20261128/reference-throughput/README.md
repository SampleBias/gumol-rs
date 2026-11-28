# Reference CXCR4 throughput and compute budget

**The approved 20 ps benchmark started on 28 November 2026 at 14:04 UTC.** The provider confirmed one RTX PRO 6000 Blackwell Server Edition and zero retries. The committed execution record gives the provider status at its recorded check time. The provider job page shows current progress. The local monitor records both measured rates and the revised four-pilot estimate after verifying the returned data. [Execution record](run-status.json) · [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b0adf6b54072e8b716dc833)

The engineering specification selects native Gumol, reference preparation 41001, 266,965 atoms, the 310.15 K pilot seed assignment and four host threads. The conditioned coordinates passed the local model preflight. The two prior numerical agreement checkpoints came from separate 32-step pressure runs. [Benchmark specification](spec.json) · [Two-checkpoint numerical result](../native-cxcr4/README.md)

## Measurement

Run fixed-volume NVT at 2 fs for 5,000 steps, save a trajectory frame and checkpoint at 10 ps, then launch a fresh worker process from the verified checkpoint. Collect the second frame and checkpoint at 20 ps. The runner validates the device counters, constraint samples, frame contents and checkpoint lineage. It copies, verifies, restores and reads both segments before recording elapsed time and peak worker memory. Use the two interval rates, their combined worker rate and the rate including local backup, restore and readback. Cloud startup and transfers belong in the separate billing record. [Measurement runner](../../../../../scripts/phase7_sustained_benchmark.py) · [Restored trajectory readout](../../../../../scripts/phase7_pilot_readout.py)

The local rehearsal verified the packaged worker and model inputs, selected velocity seed 280490468 and thermostat seed 180768925, and used the packaged monitor to reread the archived two-segment, 32-step reference NPT control. The monitor counted eight archived frames and the native frame reader counted four in the second segment.

## Funding decision

The approved ceiling is **$44 for one attempt**, corresponding to 16 GPU-hours at $2.75/hour. The submitted job requests 15 h 45 min, reserving 15 minutes for startup. The 2,000-step reference heating run averaged 4.344 seconds per step. Transferring that wall time per step to the planned 10,000 steps gave a prelaunch scheduling estimate of **12.07 hours and $33.18**. The heating run used 1 fs and a temperature ramp. [Heating receipt](../../20261126/phase-07-qualification/cxcr4-heating-return.json) · [Provider billing and rates](https://huggingface.co/docs/hub/en/jobs-pricing)

| Workload | Planning basis at this GPU rate | GPU-days | Compute USD |
| --- | --- | ---: | ---: |
| Four 1 ns NVT pilots, two seeds at each temperature | Heating wall time per step projected to 2 fs | 101 | 6,636 |
| Two 8 ns membrane preparations at 310.15 K | 32 native NPT steps at 1 fs | 2,154 | 142,191 |
| Two 8 ns membrane preparations at 330 K | 32 native NPT steps at 1 fs | 2,051 | 135,347 |

The 32 ns membrane scenario uses the two consecutive 4 ns windows specified per preparation and temperature. The short-run step loops included trajectory writes every four steps. The study cadence is every 10,000 NPT steps. The resulting **$277,538** is an order-of-magnitude scenario. A funding estimate requires sustained semi-isotropic NPT timing at the study cadence. More equilibration may be necessary if a preparation misses the membrane criteria. These compute figures exclude cloud allocation overhead, separate storage charges, failures and reruns. At the intended cadence, one copy of the four pilot trajectories occupies 2.56 GB and one copy of the four 8 ns equilibration trajectories occupies 20.50 GB. [Native NPT timings](../../20261126/phase-07-qualification/cxcr4-rtx-ordered-restart.json) · [Membrane criteria](../../20261126/phase-07-qualification/MODEL_QUALIFICATION.md) · [Four pilot cells and calculations](prelaunch-budget.json)

The reference NVT measurement can replace the heating-based pilot estimate. Applying its rate to preparation 41002 and to 330 K assumes similar performance. For the paper, the completed work supports agreement of force components and relative potential energies at the two frozen reference checkpoints. Membrane equilibration, E343K qualification and the first four scientific pilots remain outstanding.

## Reproduction

From the repository root, regenerate the prelaunch budget. After the cloud run, use the benchmark hash in the provider log, verify the returned backup against its terminal record, and supply the returned benchmark and its expected hash to the calculator.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput
python3 -B "$gate/reference_budget.py"
python3 -B "$gate/reference_budget.py" --benchmark "$returned_benchmark" --sha256 "$expected_sha256"
```

The local launch package, job request and rehearsal readout are in `/home/s4mpl3bi4s/.cache/rust-tmp/gumol-ref-throughput.d87tywMv`. The package SHA-256 is `ae792f3b626c3ae9e64ae7655335944bfd33b91ee2463dac167d78b2ab469acf`. The portable specification SHA-256 is `ab6e7aecfaf535a5ee0cc642e82b3017ca337daff7c6ceee0a127459838ed27e`. The source tree contains the specification and budget. The local package contains the model inputs and executables.
