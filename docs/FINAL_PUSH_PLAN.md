# Final Push Plan

Status: **approved; execution in progress** · Baseline: `a8a272f` · 2026-11-05

## Objective and scope

Make Gumol and the study workflow ready to conduct the SOD3/CXCR4 comparison documented in [CANDIDATE_STUDY.md](../research-results/20261030-sod3-cxcr4/CANDIDATE_STUDY.md), then execute and analyze it once the gates below pass. Production readiness here means fit for this specified study and its documented hardware and models; it does not imply validation for all simulation or radiation workflows.

The working candidate panel has eight constructs: SOD3 canonical, C195S, R213G and N180A/R186A control; CXCR4 canonical, R334X, E343K and E343D. Compare within each protein at 310.15 K and 330 K. The candidate study describes five seeds and 20 ns per screen: 80 trajectories and 1,600 ns total, before lead extensions and equilibration. The older [study manifest](../examples/study_manifest.toml) covers only two truncated reference constructs and is not an executable specification for this panel. Resolve which design is authoritative before freezing inputs. Thermal stress is not oxidative chemistry or radiation; neither is currently a modeled study condition. MD readouts do not directly establish biological function or efficacy.

## Index of current state

| Area | What exists | Status and evidence |
| --- | --- | --- |
| Engine and CLI | CPU engine, optional PME/GPU, simulation and study input tooling, JSON CLI contract, CI and release packaging | Existing fixture checks and historical release tests are useful but do not establish current study readiness. GPU tests can skip without CUDA; actual study configurations require separate validation. See [CLI contract](AGENT_CLI.md) and [CI](../.github/workflows/ci.yml). |
| POPC force field | Restored explicit-pair conversion and native GROMACS comparisons | Earlier conversions omitted 45,568 source pairs and are invalid for this purpose. Corrected static comparisons on correlated or shared-start frames are encouraging diagnostics, not a prospective or ensemble pass. [Record](../research-results/20261030-sod3-cxcr4/gates/20261104/multiconfig/README.md). |
| Pressure and constraints | Angular stress corrected; small constraint and SETTLE reference experiments | Constraint virial remains outside the production integrator; timing, pressure coupling and long-term behavior remain unresolved. Constrained pressure-coupled simulations are blocked. [Progress](../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/PRESSURE_PROGRESS.md). |
| Membrane and peptide | POPC diagnostic and protocol sketches | No validated equilibrated POPC ensemble or WALP23 gate. Dispersion convention and membrane observables require independent validation. [Dispersion record](../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/README.md). |
| SOD3 | Sequence audits, truncated scaffolds, metal-state hypotheses and reduced-state MCPB model-generation probe | Full assembly, tail, glycan choices and metal force field remain open. No SOD3-specific QM parameterization or validated production topology exists. [Metal record](../research-results/20261030-sod3-cxcr4/gates/20261105/sod3-metal/README.md). |
| CXCR4 | Audited 3ODU and 8K3Z starting scaffolds | Neither contains the studied tail variants; state, missing regions, membrane embedding and force field remain unresolved. The isolated 8K3Z receptor is not proven to retain its active conformation. [Candidate design](../research-results/20261030-sod3-cxcr4/CANDIDATE_STUDY.md). |
| Execution and analysis | Candidate rationale, seeds and preliminary readouts | No candidate production trajectories or rankings; selections, primary endpoints, thresholds, lead rule and compute budget need a frozen protocol. Previous 30-step CPU timing is too short to forecast throughput. |

Historical records refer to temporary environments, ignored source files and sometimes dirty or older revisions. They are evidence for their stated runs, not proof that the current checkout or host passes. The older [handoff](HANDOFF.md) and [roadmap](ROADMAP.md) contain general development ideas; assess them against current code before treating their priorities as outstanding work.

## Ordered work and gates

### 1. Freeze the scientific protocol and execution contract

- Reconcile the older manuscript matrix with the expanded candidate panel. Record construct identities and numbering, biological question, tissue/use case, controls, temperatures, salt, ensembles, seeds, screen duration, and whether 100 ns includes the screen. Define the lead-selection rule and treatment of failed or missing runs.
- Decide SOD3 assembly, mature sequence, glycans, disulfides, metal oxidation/protonation states and sensitivity models; decide CXCR4 active/inactive starting state, termini, flexible-tail modeling, disulfides and membrane composition. Record known uncertainty and choices requiring scientific expertise.
- Before candidate outcomes are examined, specify primary and secondary readouts, atom/residue selections, comparison direction, acceptance limits, equilibration exclusion, replicate-level statistics, uncertainty and ranking rules. Document what the model can and cannot answer and the required activity, secretion, signaling and migration follow-up.
- Record host, budget, storage, software versions and source licenses; pin source hashes and executable revision. Restore ignored inputs and reproducible environments using documented recipes, not assumed local paths.

**Gate:** a reviewed, versioned protocol and decision log, with numerical validation tolerances defined prospectively from reference uncertainty and scientific requirements. Unresolved choices are listed as blockers, not silently filled in.

### 2. Establish engine and workflow baseline

- Run the repository's required CPU checks, CLI contract tests and release build on the chosen revision, including PME-feature coverage. Fix regressions and formatting issues; preserve legacy CLI, JSON behavior and non-destructive validation. Record exact commands and results.
- Audit actual imported interactions, warning messages, exclusions, 1–4 scaling and rigid-water targets. Verify reproducible conversion, identity and atom ordering, and provenance through each conversion. Keep the incomplete-pair conversion blocked.
- Compare component energies and forces with independent GROMACS and/or OpenMM references on new, representative independently prepared configurations at matched settings; quantify reference convergence, numerical error and cutoff/PME sensitivity against thresholds declared in step 1. Include constraints and relevant force-field terms.
- Audit study execution for seed isolation, output paths, restart/checkpoint fidelity, failure detection, reproducibility, logs and machine-readable provenance. Implement missing capabilities in the owning crate; preserve CPU-only builds.

**Gate:** checks pass with archived reproducible evidence; warnings are explained by topology-level evidence; the selected numerical settings pass prospective reference comparisons. A skipped GPU check is recorded as skipped.

### 3. Close pressure, water and membrane gates

- Resolve the constraint-virial derivation and synchronized time level for the integrator and barostat; implement it with appropriate cell-scaling and thermostat semantics. Validate forces, full stress tensor, constraint residuals and energy behavior against independent references, from simple coupled constraints through realistic water, including 2 fs and longer trajectories.
- Establish and validate the selected dispersion correction and pressure convention. Run pressure-coupled tests with declared settings, comparing appropriate observables and uncertainty to independent references. Do not use the exploratory correction as evidence that the pressure gate has passed.
- Validate independently equilibrated POPC replicas, including area per lipid, thickness, stability and uncertainty under a justified protocol. Complete the WALP23 in POPC reference gate before receptor work, with predeclared tolerances and independent replicates. Investigate failed gates rather than changing thresholds after results.

**Gate:** constrained pressure coupling, water dynamics, POPC and WALP23 all pass their reviewed criteria. NVT production does not remove the need to validate any pressure-coupled equilibration used to prepare its starting configurations. If this cannot be closed, evaluate a separately validated external preparation route and its transfer semantics through an explicit protocol amendment.

### 4. Build and validate study systems

- SOD3: prepare the agreed complete constructs and assembly; audit sequence, mutation numbering, disulfides, missing regions, glycans and protonation. Review metal coordination alternatives, water, charge and spin; obtain justified QM geometries, Hessians and ESP/RESP data with compatible tooling, derive state-specific parameters and validate geometry, charges, stability and relevant experimental comparisons. The existing reduced MCPB probe is model generation only; oxidized bridged His113 and coordination choices remain unresolved. Treat alternate states as sensitivity analyses when scientifically justified.
- CXCR4: build a common sequence-defined reference and all tail variants, document modeled regions and uncertainty, choose and justify conformational state, prepare protonation/disulfides and embed in validated POPC with solvent and ions. Check receptor geometry, membrane orientation and variants through every conversion.
- For every construct, audit sequence, topology, atom mapping, total charge, interactions, clashes, constraints and periodic box; save provenance, hashes and parameter sources. Define selections by verified residue mapping rather than placeholder topology indices.

**Gate:** reviewed model and topology dossiers for all eight constructs; each proposed comparison uses a consistent, justified background and passes its identity and structural checks. A missing or scientifically indefensible model blocks the affected comparison.

### 5. Pilot, capacity and production readiness

- Minimize and equilibrate independent preparations, then run independently seeded pilots long enough to assess constraints, drift, temperature, membrane and protein behavior, metal geometry, output integrity and restart equivalence. Set pilot durations and failure limits before runs and record deviations.
- Measure sustained throughput on the actual target systems and host, including PME and I/O; calculate wall time, cost, storage and backup requirements for the full matrix plus equilibration and lead extensions. Validate actual GPU execution and numerical agreement on the intended configuration if GPU is selected; otherwise use the validated CPU path. Optimize only measured bottlenecks and repeat affected numerical checks.
- Exercise interruption, restart, monitoring, disk-full/error handling and complete data recovery; freeze executable, inputs, environment and analysis versions. Verify release archive attribution and a clean installation.

**Gate:** pilot report and realistic resource budget accepted; reproducible runs and recovery demonstrated; every prerequisite above has passed or the protocol has an explicitly reviewed alternative. No estimate of calendar duration is credible until throughput and resource availability are measured.

### 6. Conduct, analyze and report the study

- Run the frozen matrix with a run manifest, independent seeds, input hashes, checkpoints and recorded failures. Preserve raw data and metadata; do not silently substitute failed runs or alter criteria.
- Apply frozen equilibration and analysis rules. Treat independent trajectories as replicates, account for temporal correlation, report effect sizes, uncertainty and sensitivity to models and settings. Rank SOD3 and CXCR4 separately, keep controls outside candidate ranking, and report limitations and deviations.
- Apply the predeclared lead rule and run any approved extensions. Publish a reproducible methods/results package and identify experiments needed to test biological claims.

**Completion:** all intended trajectories and analyses are accounted for, results and limitations are reproducible, and the requested study report is delivered. Scientific failure of a gate or hypothesis is reported as a result, not reclassified as a pass.

## Decisions and dependencies for review

1. Confirm whether the eight-construct expanded panel is the intended study, or identify the authoritative design and any oxidative/radiation conditions to add. Those conditions require separate parameterization and validation.
2. Agree the target biological use, acceptable model uncertainty, primary outcomes and scientific reviewer for the metal and receptor models.
3. Choose available compute hardware, budget and storage after the pilot estimates; identify access to suitable QM software and expertise. These external resources can determine feasibility and schedule.
4. Resolve 100 ns lead accounting and selection criteria before screening. Approving this plan authorizes the preparation and validation work; production execution should follow the recorded readiness gates and available resource decisions.

## Evidence and handoff

Maintain a gate ledger alongside the research records: criterion, protocol version, owner, inputs and hashes, command or method, reference, result, deviations, pass/fail, reviewer and artifact location. Keep large trajectories and generated outputs out of Git; preserve retrievable storage locations and checksums. Record failed and inconclusive attempts. The next implementation step after approval is protocol reconciliation and a reproducible baseline, followed by the dependent gates above.
