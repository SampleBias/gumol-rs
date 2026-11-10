# Draft cloud capacity check for Phase 2

Prepared 10 November 2026. The private input and empty output directories were
synced to the account's Jobs bucket, but the submission returned HTTP 402:
the personal account's prepaid credit balance was insufficient. No Job was
created. After the user added credits, a retry was accepted as Job
`6af34a06ab34849891ac57df` on 10 November 2026; its recorded initial state was
`SCHEDULING` while the container image was pulled. The Job later completed and
its downloaded results passed their recorded checks; see the [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_POPC_CAPACITY_RESULT.md).
This is a bounded capacity and CPU/GPU agreement measurement, not a physical
membrane benchmark or production allocation.

The local bundle at `dev_archive/generated/phase2-hf-capacity-20261110/input`
contains the current tracked project files and the hash-verified historical
pure POPC topology, minimized coordinates and preparation manifest. It is
approximately 81 MiB. The bundle manifest SHA-256 is
`4ba5209ec8a67df98f1167f1381b4eccc7ce25450b0584c4e9776d2be83ff437`.
It includes private source and must be treated accordingly. Its contents are
verified again inside the Job before the scientific executable is built.

The draft uses one L4, the `nvidia/cuda:12.6.3-devel-ubuntu24.04` image and
the existing fixed-cell ten-step capacity protocol. Although the runner
installs Rust 1.97.0, the repository's `stable` toolchain override selected
Rust 1.99.1 in the actual Job; its logged toolchain must be retained and
considered when comparing with the local Rust 1.97.0 results. The source runner
now explicitly selects Rust 1.97.0 for future bundles; the original bundle is
retained unchanged. The job
records hardware and software, runs CPU and required-GPU cases sequentially,
checks their force/energy agreement and constraint histories, and writes its
manifest and logs to a private output volume. It includes build and package
installation time, and may fail or time out before producing a measurement.
It has not yet been tested on this cloud image or GPU. The calculation is
fixed-cell and does not measure pressure, equilibration, production I/O,
restarts, or sustained long-run throughput.

Hugging Face lists one L4 at $0.80/hour and bills Jobs by the minute while
starting or running. The draft sets a one-hour timeout and one attempt; any
storage charges are separate. A positive credit balance is required. Confirm
the applicable account billing and rate before submission. See the provider's
[Jobs pricing](https://huggingface.co/docs/hub/jobs-pricing) and
[local volume documentation](https://huggingface.co/docs/hub/jobs-configuration#volumes).
The connected account and local client are authenticated as the same user.
The local credential successfully synced the bundle to the private Jobs bucket;
job creation was rejected for insufficient prepaid credits.

The command below passed `--dry-run`; a subsequent submission synced the
private bundle but was rejected before the Job was created. The later retry
reused the synced data and submitted the billed job. The command below is
retained for provenance; running it again would submit another billed job:

```bash
dev_archive/generated/phase2-hf-capacity-20261110/client/bin/hf jobs run \
  --flavor l4x1 --timeout 1h --attempts 1 \
  --volume dev_archive/generated/phase2-hf-capacity-20261110/input:/home/s4mpl3bi4s/gumol-rs:ro \
  --volume dev_archive/generated/phase2-hf-capacity-20261110/output:/outputs:rw \
  nvidia/cuda:12.6.3-devel-ubuntu24.04 -- \
  bash /home/s4mpl3bi4s/gumol-rs/scripts/phase2_hf_capacity_job.sh
```

After completion, retrieve the output volume using the sync command printed by
the client, retain the job ID and actual billing, inspect the manifest and
failures, and validate the settings on the target GPU. A successful ten-step
measurement informs a later allocation decision; it cannot authorize the five
50 ns production replicas or establish Phase 2 acceptance.

## Prepared 100-step RTX PRO 6000 follow-up

A separate [100-step protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-100-step-protocol-v1.json)
keeps the prepared POPC system, model, 1 fs timestep and CPU/GPU numerical
checks. It records all individual step times and retains slow events. The
capacity example now accepts the explicit 100-step option; the original
ten-step default remains. The runner explicitly sets Rust 1.97.0; the prior
L4 measurement used Rust 1.99.1, so compiler and run-length differences must
be considered when comparing them.

The private bundle at `dev_archive/generated/phase2-hf-capacity-100-20261110/input`
contains 2,157 hash-checked files; its manifest SHA-256 is
`6ce7483faccf167fa4c37c9be5bbd57726493f00eae43bd6b8f3bbf5d77a34be`.
An `hf jobs run --dry-run` confirmed the RTX PRO 6000 flavor, one-hour timeout,
single attempt, `PHASE2_CAPACITY_STEPS=100` and private input/output volumes.
After user approval, the follow-up was submitted as Job
`6af34f61ab34849891ac6724`. It failed during the CPU capture with exit code
-6 after 19 completed steps; stderr reports a 2 MiB memory allocation failure.
The CPU worker had the existing 2 GiB virtual-address-space limit and peaked at
1,490,656 KiB RSS. The GPU capture did not start, so this attempt provides no
RTX timing or CPU/GPU comparison. Its retained raw manifest is
`dev_archive/generated/phase2-hf-capacity-100-20261110/output/capacity/manifest.json`,
SHA-256 `9117d939fdf166f0699e5366266ae23c7d2595585e4132343de5a345517ca41b`.
The failure is consistent with the resource cap but does not prove its cause;
preserve the partial history and failed attempt. The
provider lists the RTX PRO 6000 at
$2.75/hour, with storage charges separate. A one-hour maximum is a budget
limit, not a guarantee that setup and the measurement will succeed.

The longer check may improve the estimate of fixed-cell step timing and reveal
slow events. It cannot infer equilibrium structure or replace physical sampling;
representative pressure moves, output, restart and sustained-rate checks remain
necessary before budgeting a production run.

## Prepared resource follow-up

The separately versioned [resource follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-100-step-resource-followup-v1.json)
retains the failed manifest and the 100-step scientific settings. It measures
the GPU first, then CPU; the CPU address-space cap is explicitly raised from
2 GiB to 4 GiB, and each backend's wall limit from 900 to 1,200 seconds. If
the CPU calculation fails after a completed GPU capture, the GPU timing remains
available as an incomplete, unvalidated result. CPU/GPU agreement requires
both captures to complete.

The new private bundle is
`dev_archive/generated/phase2-hf-capacity-resource-v3-20261110/input`; its
manifest SHA-256 is
`06ceb54ca649db2eb41720b6a38eb3f5bbf51ee2e3e8fc4924cc79058e8ce95b`.
Its file hashes, 4 GiB child-process limit, and launch configuration were
checked locally. After user approval, the follow-up was submitted as Job
`6af354919737d9a9e0912307`, using one RTX PRO 6000, one attempt and a one-hour
timeout. It incurs additional billing at the provider's listed rate, plus any
storage charges. The GPU worker failed at initialization before any step:
the CUDA 12.6 NVRTC in the selected image rejected the device's `compute_120`
architecture. The CPU follow-up did not run. The raw manifest is
`dev_archive/generated/phase2-hf-capacity-resource-v3-20261110/output/capacity/manifest.json`,
SHA-256 `75db826b176c84afba5290c562606a35f902c3c7524b90255858f43d09f2777e`.
This failed GPU attempt supplies no RTX throughput measurement. It does not
erase the earlier CPU allocation failure.

## Prepared CUDA 12.9 follow-up

The GPU initialization failure above was caused by the chosen CUDA 12.6
runtime compiler rejecting `compute_120`. A local NVRTC 12.9 query reports
support for that architecture. A new runner preflight checks the actual GPU
and NVRTC architecture list before building; its supported and unsupported
paths were exercised locally. The candidate image is
`nvidia/cuda:12.9.1-devel-ubuntu24.04`; neither its cloud execution nor the
100-step RTX result has been validated yet.

The new private bundle, including both earlier failure manifests, is at
`dev_archive/generated/phase2-hf-capacity-cuda129-20261110/input`; its manifest
SHA-256 is
`e004df70a50bbe1e8ccdfde1e4f8d8565201eee0976ecb7cff6bc53e39c47b83`.
All 2,161 files passed a local hash check. A launch dry run selected one
RTX PRO 6000, one attempt, a one-hour timeout, 100 steps, the 4 GiB resource
follow-up and the CUDA 12.9 image. After user approval, the additional billed
attempt was submitted as Job `6af35898ab34849891ac7a89`. No result or GPU
speed is implied by its preflight or submission.

The Job subsequently passed its source-bundle and NVRTC preflight: CUDA 12.9
reported `compute_120` support on the RTX. Its first 100-step GPU capture was
downloaded while the CPU comparison was still running. The capture reports
`[108, 0, 0]` for each required pair and Coulomb counter, and all 100 constraint
records pass, with maximum relative error 1.00e-10. Its SHA-256 is
`fb7dcf571d165c7de180b3c8ba4376ba0fb1378784e785e7b69918cb73c9632c`.
The 100 recorded GPU times average 0.6702 s/step, range from 0.4200 to 3.0211
s, and give an illustrative five-worker 250 ns duration of 387.8 days at 1 fs.
All steps are included. This is a preliminary fixed-cell estimate: the final
manifest, source-lock checks and CPU/GPU force comparison were not yet
available, and equilibration, pressure, output overhead, long-run behavior and
replica concurrency were not measured. The CPU comparison subsequently
completed and the final manifest passed; see the [RTX result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_RTX_POPC_CAPACITY_RESULT.md).
