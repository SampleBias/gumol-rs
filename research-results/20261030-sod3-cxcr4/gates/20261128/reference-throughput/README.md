# Reference CXCR4 throughput and compute budget

**The 20 ps reference CXCR4 benchmark completed on 29 November 2026 at 00:51 UTC.** One RTX PRO 6000 ran two 10 ps segments with a fresh-process restart. The verified rate was **0.04453 ns/day** including local backup, restore and readback. The elapsed-time compute estimate was **$29.70** against the $44 ceiling. Invoice confirmation is outstanding. [Benchmark](benchmark.json) · [Execution record](run-status.json)

The engineering specification selects native Gumol, reference preparation 41001, 266,965 atoms, the 310.15 K pilot seed assignment and four host threads. The conditioned coordinates passed the local model preflight. The two prior numerical agreement checkpoints came from separate 32-step pressure runs. [Benchmark specification](spec.json) · [Two-checkpoint numerical result](../native-cxcr4/README.md)

## Measurement

Run fixed-volume NVT at 2 fs for 5,000 steps, save a trajectory frame and checkpoint at 10 ps, then launch a fresh worker process from the verified checkpoint. Collect the second frame and checkpoint at 20 ps. The runner validates the device counters, constraint samples, frame contents and checkpoint lineage. It copies, verifies, restores and reads both segments before recording elapsed time and peak worker memory. Use the two interval rates, their combined worker rate and the rate including local backup, restore and readback. Cloud startup and transfers belong in the separate billing record. [Measurement runner](../../../../../scripts/phase7_sustained_benchmark.py) · [Restored trajectory readout](../../../../../scripts/phase7_pilot_readout.py)

The local rehearsal verified the packaged worker and model inputs, selected velocity seed 280490468 and thermostat seed 180768925, and used the packaged monitor to reread the archived two-segment, 32-step reference NPT control. The monitor counted eight archived frames and the native frame reader counted four in the second segment.

The two worker intervals measured 0.04473 and 0.04436 ns/day. The integrator step loop accounted for 38,738 of 38,804 seconds in the end-to-end measurement, or 3.87 seconds per step. The worker recorded aggregate loop time. Attributing it to individual operations requires a profile. The run contributes zero scientific pilots. [Segment timings and verified readout](benchmark.json)

## Funding decision

The approved ceiling was **$44 for one attempt**, corresponding to 16 GPU-hours at $2.75/hour. The submitted job requested 15 h 45 min, reserving 15 minutes for startup. The 2,000-step reference heating run averaged 4.344 seconds per step. Transferring that wall time per step to the planned 10,000 steps gave a prelaunch scheduling estimate of **12.07 hours and $33.18**. The heating run used 1 fs and a temperature ramp. [Heating receipt](../../20261126/phase-07-qualification/cxcr4-heating-return.json) · [Provider billing and rates](https://huggingface.co/docs/hub/en/jobs-pricing)

| Workload | Planning basis at this GPU rate | GPU-days | Compute USD |
| --- | --- | ---: | ---: |
| Four 1 ns NVT pilots, two seeds at each temperature | Measured 310.15 K NVT rate with the same recovery schedule | 89.82 | 5,928 |
| Two 8 ns membrane preparations at 310.15 K | 32 native NPT steps at 1 fs | 2,154 | 142,191 |
| Two 8 ns membrane preparations at 330 K | 32 native NPT steps at 1 fs | 2,051 | 135,347 |

The 32 ns membrane scenario uses the two consecutive 4 ns windows specified per preparation and temperature. The short-run step loops included trajectory writes every four steps. The study cadence is every 10,000 NPT steps. The resulting **$277,538** is an order-of-magnitude scenario. A funding estimate requires sustained semi-isotropic NPT timing at the study cadence. More equilibration may be necessary if a preparation misses the membrane criteria. These compute figures exclude cloud allocation overhead, separate storage charges, failures and reruns. At the intended cadence, one copy of the four pilot trajectories occupies 2.56 GB and one copy of the four 8 ns equilibration trajectories occupies 20.50 GB. [Native NPT timings](../../20261126/phase-07-qualification/cxcr4-rtx-ordered-restart.json) · [Membrane criteria](../../20261126/phase-07-qualification/MODEL_QUALIFICATION.md) · [Four pilot cells and calculations](prelaunch-budget.json)

The measured reference NVT rate supersedes the heating-based pilot estimate. Applying the result from preparation 41001 at 310.15 K to preparation 41002 and to 330 K assumes similar performance. The four-pilot estimate excludes equilibration. [Measured budget](measured-budget.json) For the paper, the completed work supports agreement of force components and relative potential energies at the two frozen reference checkpoints. Membrane equilibration, E343K qualification and the first four scientific pilots remain outstanding.

## Reproduction

From the repository root, regenerate the prelaunch and measured budgets. The second command uses the benchmark digest recorded in the provider log. The execution record also identifies the returned archive and the terminal backup record.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput
python3 -B "$gate/reference_budget.py"
python3 -B "$gate/reference_budget.py" --benchmark "$gate/benchmark.json" \
    --sha256 a37504c8415d1e343faced4f42ede46948a6ef3e8e950365d9a7e57a2349e0d2
```

The local launch package, job request and rehearsal readout are in `/home/s4mpl3bi4s/.cache/rust-tmp/gumol-ref-throughput.d87tywMv`. The package SHA-256 is `ae792f3b626c3ae9e64ae7655335944bfd33b91ee2463dac167d78b2ab469acf`. The portable specification SHA-256 is `ab6e7aecfaf535a5ee0cc642e82b3017ca337daff7c6ceee0a127459838ed27e`. The source tree contains the specification and budget. The local package contains the model inputs and executables.
