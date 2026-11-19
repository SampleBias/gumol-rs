# Design: 1,000-step POPC GPU pressure-coupled sample

**One bounded engineering sample completed.** This design supports the
[Phase 2 closure plan](phase-02-closure-plan.md) and does not change the
production candidate or its acceptance criteria. The
[four-thread result](phase-02-gpu-pilot-20261119-completed.md) passed its scoped
checks within the one-hour limit; the earlier failed attempt is retained.

## Question and scope

Can the current constraint-order candidate complete a short moving,
pressure-coupled POPC trajectory on an explicitly required GPU, and what
whole-process and per-step costs does it show? Check the reported geometry,
device activity, backend force/energy consistency and a short restart replay.
This is one 1 ps trajectory, not evidence of equilibration, physical membrane
properties, independent ensemble correctness, WALP behavior or sustained
production throughput.

## Candidate and inputs

Use one Hugging Face RTX PRO 6000 with the CUDA 12.9 image previously used for
the [100-step fixed-cell run](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_RTX_POPC_CAPACITY_RESULT.md),
subject to an actual device/NVRTC preflight. Record the image digest, driver,
CUDA, GPU model, host, Rust/toolchain, build features, thread count, source
snapshot and binary hashes. Require strict GPU mode and record actual pair
and Coulomb execution and fallback/error counters separately. Record what
work remains on the CPU; GPU activity does not imply that all components,
including PME, execute on the device.

Use the 32,512-atom POPC topology, coordinates and saved frame used by the
[1 ps CPU pilot](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/npt-membrane-pilot-v1.json).
Verify the retained source manifests and input hashes; record the exact hashes
in a new launch manifest. The saved frame is a geometry frame, not an exact
restart or an equilibrated membrane. Freeze the dirty source snapshot and all
runner/auditor inputs before building; a Git HEAD hash alone is insufficient.

Keep the pilot's 1 fs velocity Verlet, hydrogen-bond constraints, seeded CSVR
(303.15 K, 100 fs coupling, seed 20261202), semi-isotropic experimental
molecular Monte Carlo (1 bar, maximum volume change 100 Å³, proposal every
four steps, seed 20261111), 10 Å cutoff, PME order 6 and 0.5 Å spacing,
requested accuracy `1e-9`, unshifted LJ and dispersion correction. These are
development settings, not a selection of production defaults.

## Run and timing

1. Verify private input bundle hashes, free output space, executable and GPU
   preflight. Start with a new output directory and write a launch manifest
   before starting dynamics. Failure stops the run and is retained.
2. Run steps 1–500 and write a complete checkpoint at step 500. Restore that
   checkpoint with the required GPU provider correctly reattached, then run
   steps 501–1000 and write a final checkpoint. Capture per-step constraint
   history and timing, every pressure trial and decision, and frames every
   100 steps. Checkpoints, histories and counters must remain contiguous.
3. As a separate bounded replay, restore the step-500 checkpoint and rerun
   steps 501–508. Compare those states and trial records with the recorded
   continuation. The main trajectory remains 1,000 steps; replay adds eight
   diagnostic steps. Verify random-state and proposal-counter continuity where
   exposed, and report any unavailable field explicitly.
4. Compare CPU and GPU forces and potential energy on the same saved initial
   and final geometries, rather than comparing independently diverging
   trajectories. Record the numerical mode, exact reconstructed force field,
   timings and per-component errors. These are same-engine backend checks,
   not independent force-field references.

Time initialization, compilation, both main segments, proposals, checkpoint
I/O, replay, comparisons and finalization separately; retain every step time
and do not remove slow observations. Record peak host RSS, sampled device-wide
GPU memory and sampling limitations. Record both trajectory-only and
whole-job elapsed rates. One-hour execution is the upper limit: configure one
attempt with a 3,600 s provider timeout and an internal 3,000 s work deadline,
leaving up to 600 s for orderly stop, partial artifact publication and a final
manifest. The watchdog must terminate and reap children and record incomplete
status; provider termination or transfer delays can still prevent finalization.
No automatic retry or second billed job is authorized by this design.

## Prospective engineering checks

- Complete exactly 1,000 main steps and 250 scheduled pressure proposals,
  with all decisions and 1,000 consecutive completed-step constraint records.
  Require unchanged constraint count, finite states and each relative
  constraint error at or below `1e-4`. Record acceptance/rejection counts;
  do not require a particular acceptance rate for this diagnostic.
- Require nonzero appropriate GPU pair and Coulomb device evaluations across
  both main segments and the replay, with zero reported fallback and device
  errors. Missing or ambiguous counters are inconclusive, not a pass. Record
  snapshots at the segment boundaries to detect a lost provider on resume.
- For each same-state comparison, require every force component to satisfy
  `abs(GPU-CPU) <= 0.01 + 1e-4*abs(CPU)` in kJ/mol/nm and the potential
  energy to satisfy `abs(GPU-CPU) <= 0.01 + 1e-5*abs(CPU)` in kJ/mol,
  the existing [capacity limits](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-protocol-v1.json).
  Require finite values and matching atom counts and settings.
- For the eight-step restart replay, apply the existing
  [restart limits](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/npt-restart-membrane-validation-v2.json):
  maximum absolute position difference `1e-4` nm, velocity difference
  `0.01` nm/ps, box length difference `1e-8` nm and constraint relative
  error `1e-4`. Require matching trial schedule and accepted/rejected
  decisions; compare the checkpointed RNG state and counters exactly where
  accessible. A missing replay, trial or required value is inconclusive.

Record every failure and its stage. A timeout, missing sample, numerical
failure or GPU fallback must not be classified as a pass. Check inputs again
after execution and hash all retained outputs; retrieve and verify the private
output separately from the job. A passing run is a scoped engineering result.

## Estimate and work needed before launch

The earlier fixed-cell GPU run averaged 0.6702 s/step; multiplying by 1,000
gives about 670 seconds or 11.2 minutes of stepping. Pressure proposals,
checkpointing, initialization, replay and backend comparisons were not part of
that estimate. The 19 November pressure-coupled attempt recorded 859 steps
before the internal deadline; proposal steps were substantially slower. See
the [partial result and threading follow-up](phase-02-gpu-pilot-20261119.md).
The fixed-cell estimate does not establish that this design fits in one hour.

The pilot implementation now captures and checks both random streams and the
barostat counter at the replay boundary. A separately built checkpoint inspector
checks the segment boundaries, input identities, frame continuity and trial
records. The runner compares the shared Gumol energy at the saved initial and
final geometries to independently constructed OpenMM Reference energies on
two PME grids. `System::potential_energy()` uses the shared CPU implementation
even for a GPU-backed system: this is an independent energy check, not a GPU
energy calculation. GPU and CPU forces are compared on the same states.

An eight-trial CPU POPC reference check on the updated engine passed its scoped
force, energy-change, proposal-decision and two-grid screens. An independent
energy calibration also passed for one saved POPC geometry. The calibration
used the same geometry twice and did not execute a GPU. Results, exact scope and
retained evidence are recorded in [the current numerical qualification note](phase-02-current-pilot-qualification-20261117.md).

The implementation includes a content-pinned private bundle builder and a
cloud watchdog that bounds setup and work to 3,000 seconds while leaving the
provider's remaining timeout for copying partial artifacts. A private-bucket
round trip preserved the input bytes but did not preserve eight executable file
modes; the successful job verified the transported contents and restored the
recorded modes to a new private scratch copy before building. Its outputs were
retrieved and checked against the recorded hashes. The automated VERS checks
passed for the job's exact source bundle, while independent review remains
blocked.

Before any future paid job, revalidate the source/input bundle, image digest,
private transport, resource limits, current price and authorization. The
completed pilot does not authorize further jobs or close the broader Phase 2
scientific and independent-review gates.
