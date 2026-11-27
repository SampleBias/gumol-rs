# Phase 8 — Production readiness and go/no-go

**Preparation underway since 26 November 2026.** Production acceptance depends on Phases 1–7. [Phase index](README.md)

This is the final review before starting the study's production screen. A
checkmark is supported by a durable evidence link and a recorded decision;
there is no automatic readiness claim based solely on a completed checklist.

## Readiness packet, 26 November 2026

**Production disposition is no-go.** Zero of the 16 planned one-nanosecond pilots qualify. The 80-replica screen and the conditional lead extensions remain pending. The numerical controls below support software development. They supply no comparative study outcome or evidence of therapeutic efficacy. [Pilot and resource record](phase-07-pilots-and-capacity.md)

**27 November update.** The local software handoff is closed. A restored structural measurement traced back through two segments to the pinned water-control origin. Substituted coordinates and a wrong origin digest were rejected. The E343D grid comparison and short reference GPU pressure/restart checks at both temperatures have also passed since the packet below. Model qualification, scientific pilots, capacity and independent final review remain open. [Handoff evidence](phase-08-application-audit.md#local-engineering-rehearsal) · [Model qualification update](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md)

The subsequent OpenMM benchmarks measured CUDA throughput at both temperatures. The original mesh failed the saved-frame comparison in OpenMM Reference. The finer mesh passed the application tolerance in OpenMM Reference and failed it on CUDA in both mixed and double precision. CXCR4 still has zero qualifying membrane windows. Reselecting the SOD3 embedding field cleared the geometry boundary for feasibility work. Both model releases remain on hold. [Model-qualification measurements and limits](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md)

| Evidence and date | Scope established | Open decision and phase to reopen |
| --- | --- | --- |
| [Phase 1 approval, 7 Nov](phase-01-approval-v0.3.md) | The user approved the versioned planning protocol, inference criteria, matrix and random streams. The decision records all three SHA-256 values. | Freeze model-specific limits and equilibration before pilot evaluation. Reopen Phase 1 for a change to any criterion. |
| [Engine closeout, 19 Nov](phase-02-development-closeout-decision-20261119.md) | A moving pure-POPC engineering pilot exercised the recorded build and pressure path. | Qualify the ensemble, settings and backend chosen for the study in Phase 2. |
| [Static SOD3 replay, 26 Nov](phase-08-application-audit.md#conditioned-sod3-readback) | Four prepared coordinate sets passed the disulfide and tetramer readbacks. | Resolve the hydrated zinc-force disagreement in Phase 3. The proposed replacement reference awaits review. |
| [CXCR4 heating, pressure trials and force refinement, 26 Nov](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#conditioned-force-refinement) | Reference 41001 passed the converged eight-trial pressure comparison and the 2,000-step fixed-cell heating check at 303.15 K. The 2 ps state passed the saved-state pressure diagnostic and the pre-heating reference passed the refined force and finite-difference pressure checks. | Qualify membrane properties, pressure and strict-device restart on equilibrated study-temperature inputs. The 11 E343D discrepancies map to four POPC phosphorus atoms and require the larger reference grid. Reopen Phases 2 and 4. |
| [Recovery, 24–25 Nov](phase-07-pilots-and-capacity.md#e343d-checkpoint-and-recovery-costs) and [analysis controls, 24–26 Nov](phase-08-application-audit.md) | Two full-size E343D engineering chains support native readback. A second host restored one chain. Synthetic screen measurements exercise the 20 ns frame grid and reporting. | Verify the released settings, separate custody of the terminal digests and recovery on the intended deployment in Phase 5. Review equilibration, sampling and measurement eligibility in Phase 6. |
| [Capacity measurements and projection, 25–26 Nov](phase-07-pilots-and-capacity.md) | At the planned cadence, one trajectory copy for 16 pilots takes 11,068,713,600 bytes. One copy for the screen takes 1,106,801,280,000 bytes. Short strict-GPU runs have measured timing and recovery evidence. | Obtain sustained rates and allowances for preparation, failures, checkpoints, backup and analysis. The user retains the allocation and budget decision in Phase 7. |

The model, analysis and execution records above identify the development inputs. The production build, hardware, accepted origins and terminal-digest custodian await selection. The Phase 2 development deferral and the approved bounded reference heating job apply only to their recorded scopes. The proposed zinc-reference change and the E343D benchmark remain pending their respective prerequisites. [Development deferrals](phase-02-development-deferrals-20261119.md) · [Qualification and spending decisions](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#resources-and-decision)

Operational and scientific owners remain unassigned. The user selects the independent application reviewer after the build and retains the final production decision. Record the owner, dated evidence and disposition for each open gate before changing that decision. [Build policy](BUILD_VALIDATION_POLICY.md) · [Change-control procedure](phase-01-change-control-v0.2.md)

For a released attempt, stop on failed constraint projection, relative constraint error above `1e-4`, nonfinite state, missing required output, incompatible inputs, corrupted bytes or an unsupported cell. Retain the failed attempt and its inputs. Pause for investigation after two consecutive 50 ps temperature means differ from the target by more than 5 K. A reviewed SOD3 donor distance more than 0.30 Å from its reference for five consecutive 10 ps frames triggers inspection. A changed reference, criterion or backend reopens the affected phases under change control. [Prospective monitoring rules](phase-01-criteria-proposal-v0.3.md)

## Tasks

- [ ] Audit every Phase 1–7 task and acceptance gate, including scientific
  reviews, failures, deviations and any approved alternative routes. Reopen
  affected phases if a dependency, input, method or threshold has changed.
- [ ] Freeze the approved protocol, construct/condition matrix, controls,
  replica seeds, screen duration, lead-extension accounting and selection
  rule; confirm all intended input and selection paths exist and are valid.
- [ ] Freeze and independently record identities of model inputs, parameters,
  engine build and settings, execution/analysis tools, reference environments,
  output plans and selected hardware; ensure the evidence can be retrieved.
- [ ] Confirm reviewed end-to-end pilot, checkpoint/restart, integrity,
  backup/restore and resource evidence applies to these exact settings and
  that the required storage and compute allocation is available.
- [ ] Confirm the analysis and statistical protocol, thresholds, uncertainty,
  failure handling, multiple-testing and candidate-ranking rules were reviewed
  and fixed before candidate production outcomes are examined.
- [x] Produce a readiness packet listing accepted evidence, validation methods
  and dates, open limitations, approved deviations, ownership, escalation and
  operational stop criteria. State what the study can and cannot conclude.
- [ ] After the application is complete, conduct and record independent
  application validation according to the [build policy](BUILD_VALIDATION_POLICY.md).
  Record how it was performed and any failures or limitations; do not claim it
  happened before it does. Reviewer selection remains deferred to the user.
- [ ] Confirm the applicable scientific and technical evidence gates are met.
  A failed, skipped, unsupported or unvalidated gate is a no-go.
- [ ] Present the readiness packet and resource commitment to the user; record
  the explicit production go/no-go decision before launching the screen.

## Acceptance gate

- [ ] All applicable phases are accepted with evidence and review; the frozen
  production setup and resources match the readiness packet.
- [ ] The user records a production go decision. If the decision is no-go,
  record blockers, owners and the phases to reopen; do not start production.

The [application workflow audit and local test procedure](phase-08-application-audit.md) records the engineering scope and the evidence still needed for a production decision.

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Current decision:** No-go — readiness work and review are not complete.

## Checklist for the paper and the first scientific result

**27 November 2026.** The minimum useful presentation today is a methods and feasibility report. Its question is whether the workflow preserves molecular simulation output and detects force errors before accepting a study run. The planned biological question is whether a construct changes its structural response to heat relative to its own reference. Zero of 16 scientific pilots qualify. The smaller CXCR4 milestones below are proposals for review. The existing matrix and production decision still apply. [Planning approval](phase-01-approval-v0.3.md) · [Study matrix](study-matrix-v0.1.csv)

### 1. Assemble the presentation from measured results

- [ ] **Write the aim and the result in separate sentences.** A result available for the abstract is “Checkpoint recovery reproduced an uninterrupted water trajectory, and a reference-force comparison detected a reproducible CUDA discrepancy on a saved CXCR4 configuration.” Introduce the 310.15 K versus 330 K protein comparison as the next scientific question. The endpoint is a structural proxy under a heat perturbation. Protein function, cell protection and therapeutic benefit require other evidence. [Study question and endpoint](phase-01-working-protocol-v0.2.md)
- [ ] **Make the force-agreement figure.** Use one saved CXCR4 frame, the same 800,895 components and the archived finer reference. On the candidate mesh, the application tolerance was exceeded by 0 components on double-precision CPU Reference, 409,842 on mixed-precision CUDA and 800,895 on double-precision CUDA. Even the CPU comparison exceeded the separate, stricter reference-convergence tolerance on 2,451 components. Give the mesh, units, precision and tolerance in the caption. Show the number outside tolerance and the maximum of |error| divided by the allowed error over all components. These are numerical agreement measurements on one configuration. Each component belongs to that same frame. [Force comparison and thresholds](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/finer-cuda-result.json)
- [ ] **Make the recovery and capacity table.** Give each row its system and duration. The 342-atom water control reproduced all 10,000 step records, two trajectory frames and the final checkpoint byte for byte across a restart. Two synthetic full-size storage passes reproduced all 16 file hashes and the predicted 11,068,713,600 bytes per trajectory panel. Allow 22,137,427,200 logical trajectory bytes for one live panel plus one uncompressed backup. Checkpoints, logs and scratch space are additional. [Recovery and storage measurements](phase-07-pilots-and-capacity.md#full-panel-local-storage-and-recovery-check-27-november)
- [ ] **Finish with a limitations slide and a costed next experiment.** Label measured results, extrapolations and planned endpoints in every figure. Report the missing membrane windows, unresolved SOD3 zinc reference and pilot count. Attach commit `b5114ba`, the input and output identities and the replay commands. For a funding estimate, divide planned simulated ns by sustained ns/day on a qualified system, then add measured setup, output, recovery and repeat costs. Until that timing exists, present any runtime as a conditional scenario. [Model status](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md) · [Capacity and resource tasks](phase-07-pilots-and-capacity.md#scientific-pilot-and-resource-tasks)

#### Radiation data for the presentation

**Gumol result.** On 27 November 2026 we ran the proton-in-water dose benchmark from commit `b5114ba`. The input specifies a flat differential fluence rate of 1 proton per cm² per second per MeV from 10 to 12.5 MeV. Integrating the repository's pinned liquid-water stopping powers analytically over that interval gives **1.6730841366635913 × 10⁻⁸ Gy/s**. The three runs below vary only the number of integration points. They measure numerical integration error for this one spectrum. [Input spectrum](../../data/advanced/dose/spectra/flat_bin_proton.toml) · [Reference and tolerance](../../data/advanced/dose/fixtures.toml) · [Full-precision results (CSV)](../../research-results/20261030-sod3-cxcr4/gates/20261127/radiation-evidence/proton-water-dose.csv)

| Integration points | Gumol dose rate (Gy/s) | Absolute relative error | Within 10⁻⁶ tolerance? |
| ---: | ---: | ---: | --- |
| 20 | 1.67308946137 × 10⁻⁸ | 3.18 × 10⁻⁶ | No |
| 200 (default) | 1.67308418991 × 10⁻⁸ | 3.18 × 10⁻⁸ | Yes |
| 2,000 | 1.67308413720 × 10⁻⁸ | 3.18 × 10⁻¹⁰ | Yes |

To reproduce, build with `cargo build --locked --offline --release -p gumol --bin gumol`. Run `target/release/gumol dose compute --material water --spectrum data/advanced/dose/spectra/flat_bin_proton.toml --quadrature 200 --output-format json` and substitute 20 and 2000 for the other rows. The default also passes `target/release/gumol dose compare --output-format json`. The reference and calculator use the same stopping-power table. Independent physical dosimetry would require a matched external measurement. [Table identity and source](../../data/advanced/dose/tables.lock.toml)

**Published biological rationale.** Abdel-Mageed and colleagues reported 35-day survival after 9 Gy whole-body gamma irradiation in mice. Survival was **52%** with SOD3-secreting mouse mesenchymal stromal cells, **9%** with reporter-control stromal cells and **10%** with saline. The authors reported an overall log-rank *p* = 0.002 across the three groups. The CSV contains their reported group percentages. The endpoint was animal survival, and all three groups received radiation. These data give a reason to investigate SOD3, while the response of the project's individual protein variants remains unknown. [Primary study, Fig. 1D](https://ashpublications.org/blood/article/113/5/1201/25627/Intravenous-administration-of-mesenchymal-stem) · [Published group data (CSV)](../../research-results/20261030-sod3-cxcr4/gates/20261127/radiation-evidence/published-mouse-survival.csv)

**Missing measurement.** For the proposed enzyme endpoint, report SOD3-specific activity in matched irradiated and sham-irradiated samples at the same temperature, with units, absorbed dose, radiation type, assay time, independent sample counts and uncertainty. Report retained activity as 100 × irradiated activity / sham activity, alongside the underlying activities. Neither the dose calculation nor the mouse survival study supplies that percentage for the project's SOD3 constructs.

### 2. Obtain the first descriptive study dataset

1. **Agree the scope before collecting outcomes.** A useful first milestone is reference CXCR4 at 310.15 K and 330 K with two separately seeded 1 ns pilots per temperature. That gives four pilot trajectories and 400 scheduled frames after accepted equilibration. This subset answers whether the reference can be run and measured reproducibly at both temperatures. Adding the already-planned E343D comparator at the same settings brings the CXCR4 subset to eight pilots. Record whether this is a staged delivery of the existing plan or an amended study. Obtain the applicable scientific review, pilot authorization and resource allocation. [Pilot release criteria](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#pilot-release) · [Change control](phase-01-change-control-v0.2.md)
2. **Release one accurate execution path.** Replay the consecutive reciprocal-force and total-force checks against the saved CPU reference. Verify matched forces and relative energies on additional preselected configurations, pressure behavior, strict GPU use and checkpoint recovery in a fresh process. Record build, device, numerical settings and all failures. A change of engine or precision requires review. The buffer-size explanation for the double-precision CUDA failure still needs a causal test. [CUDA read-order evidence](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md#consecutive-cuda-reciprocal-reads) · [Numerical criteria](phase-01-criteria-proposal-v0.3.md)
3. **Qualify and release each starting model.** Check the receptor, partners, membrane, topology and atom selections. For each required preparation, seed and temperature, compare the two frozen consecutive 4 ns membrane windows. Report area per lipid, leaflet separation, receptor displacement, lipid order and uncertainty against the frozen limits. Retain the equilibrated coordinates and reviewer decision. For SOD3, separately resolve the metal-site state and zinc-force reference, check forces on held-out geometries and recheck metal coordination, disulfides and tetramer geometry before releasing any SOD3 start. [Membrane criteria](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/MODEL_QUALIFICATION.md#cxcr4-membrane-screen) · [SOD3 reference status](../../research-results/20261030-sod3-cxcr4/gates/20261127/model-qualification/README.md#sod3-oxidized-site)
4. **Measure resources and run the reviewed pilots.** Benchmark the actual model and intended settings, including memory, output and recovery. The planned E343D benchmark uses two 10 ps intervals after release of its start. For each 1 ns pilot verify all 100 frames, temperature, constraints, structural diagnostics, restart, restored analysis and provenance. Show time series by seed, stopped runs and reasons. Present these as feasibility and short-timescale observations. [Benchmark and pilot protocol](../../research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification/README.md#sustained-benchmark) · [Analysis and reporting](phase-06-input-and-reporting.md)

### 3. Support a comparative result or expand with funding

- [ ] **Choose the comparison and freeze the analysis before production.** For a narrower candidate paper, select one ranked candidate and its same-family reference on scientific grounds. To retain the current four-group design for one contrast requires two constructs × two temperatures × five independent replicas × 20 ns, or **20 production trajectories and 400 ns**, plus equilibration and pilots. This is the workload for one contrast. A reduced panel requires a prospective amendment covering scope, seeds, multiplicity, model-specific gates and budget. E343D retains its non-ranked comparator role in the existing plan. Obtain independent application, domain and statistical review and the explicit production decision. [Panel roles and design](phase-01-working-protocol-v0.2.md) · [Change control](phase-01-change-control-v0.2.md)
- [ ] **Report the effect and its uncertainty.** Use each replica's mean aligned backbone RMSD over the frozen common core and full 20 ns. Estimate the candidate's change from 310.15 K to 330 K minus the reference's change. Show all replica values, effect in Å, four-group Welch estimate and pointwise 95% interval. Check sampling across time blocks and seeds. The current lead-decision precision target is an interval half-width of at most 0.5 Å; the full design also uses within-family Holm adjustment and the prespecified direction and eligibility rules. Report an inconclusive or unassessable result when the corresponding criteria require it. Use a separately matched experimental observable, reference uncertainty and held-out data for any future claim of agreement with experiment. [Approved planning criteria](phase-01-approval-v0.3.md) · [Inference and selection rules](phase-01-criteria-proposal-v0.3.md)
- [ ] **Fund the full scope in stages.** The existing plan calls for 16 scientific pilots, then 80 production trajectories totaling 1,600 ns across both families. Budget for equilibration, backups, failures and review separately. Longer lead extensions and experimental validation are later questions. The release, precision and resource results determine whether to proceed at each stage. [Full matrix and extension accounting](phase-01-working-protocol-v0.2.md#conditions-replicas-and-duration)
