# Phase 2 closure plan

**Status: development complete under a narrower user-approved scope;
original scientific acceptance deferred and open.** The
[development closeout decision](phase-02-development-closeout-decision-20261119.md)
records the selected candidate and limits. This plan retains the original
[Phase 2](phase-02-engine-and-reference-validation.md) acceptance tasks and
does not approve new spending or production. Maintain the detailed
[remaining-work inventory](phase-02-remaining-work.md) and preserve failed and
inconclusive results. Original scientific acceptance remains open until its
applicable gates and acceptance checklist are met.

**Development sequencing update, 19 November 2026:** The user has tabled
independent review, further scientific validation and further automated VERS
runs. The [deferral record](phase-02-development-deferrals-20261119.md)
distinguishes the approved narrower development closeout from the original
scientific acceptance scope. The remaining gates below are not marked passed.

## Current position

The [16 November evidence matrix](phase-02-evidence-matrix-20261116.md)
records the first artifact audit, candidate settings and task coverage.

- Independent static force and conditional pressure-trial comparisons exist
  for prepared full POPC and WALP23/POPC. They do not establish a sampled
  membrane ensemble or the behavior of every intended study model.
- Three matched-momentum water replicas at each of 1 and 2 fs passed the
  frozen engineering screens; previous unresolved water outcomes and
  pressure-coupled replay failures remain recorded. The passing result does
  not qualify the legacy pressure path or GPU execution. See the
  [water assessment](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MATCHED_WATER_ENSEMBLE_RECOVERY_V3_20261114.md).
- Experimental NPT checkpointing passed bounded split-run checks. One 1 ps
  CPU pilot per membrane passed engineering and segment audits; neither
  equilibration nor physical agreement was assessed. Measured whole-process
  rates were 0.01153 and 0.01292 ns/day, respectively. See the
  [pilot result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_PILOT_RESULT_20261115.md).
- A [1,000-step moving POPC GPU pilot](phase-02-gpu-pilot-20261119-completed.md)
  passed its scoped counter, force, energy-reference, constraint and short
  replay checks. Its one-picosecond sample does not establish equilibration,
  long-run performance or the other membrane, model and independent-review gates.
- Production backend, target hardware and budget are undecided. The approved
  [Phase 1 planning criteria](phase-01-approval-v0.3.md) do not authorize the
  250 ns POPC benchmark, paid jobs or a substitute backend. Reviewer selection
  remains deferred under the [build policy](BUILD_VALIDATION_POLICY.md).

## Critical path and gate register

Each gate requires a durable report with the author, date, source revision,
frozen protocol and inputs, environment, commands, exact criteria, results,
failures and limitations. Mark it complete in the phase checklist only when
its pass evidence exists. A failure or insufficient sample is an open gate;
predeclare any new investigation and retain the original result.

### 1. Freeze the candidate and evidence matrix — open

1. Create a versioned candidate manifest specifying Gumol revision, build
   features, CPU/GPU and precision, hardware, PME and cutoff/dispersion
   settings, integrator, timestep, thermostat, constraint and momentum
   conventions, pressure algorithm, cell shapes, system types, reference
   engines and output/restart settings. Record undecided fields explicitly.
   The current 1 fs molecular Monte Carlo route is a candidate, not a
   production selection. Include a 2 fs route only if it is intended and
   independently qualified.
2. Map every original Phase 2 task to applicable system/path combinations,
   a prospective protocol, numerical limits, evidence location and status.
   Include water, pure POPC, WALP23/POPC, relevant SOD3 metal systems and
   CXCR4/membrane as those models become available. Identify unsupported cell
   shapes or excluded paths and why they cannot be selected accidentally.
3. Verify that required local ignored inputs, raw pilot outputs, manifests and
   reference environments can actually be recovered and match their recorded
   hashes; put the evidence in the agreed durable store. Hashes alone do not
   authenticate provenance. Record missing artifacts as blockers, not passes.

**Exit:** versioned candidate and coverage matrix, with each gap assigned an
owner or explicit dependency and the relevant evidence recoverable. Reopen
affected gates on material source, model, hardware or settings changes.

### 2. Qualify force fields and numerical paths — open

1. Audit source-to-engine atom mapping, masses, units, charges, all bonded
   terms, constraints, water, exclusions, 1–4 terms, LJ, electrostatics and
   dispersion for each selected system. Include metal-site parameters and
   actual prepared study models when Phase 3/4 supplies them.
2. Freeze independently prepared, representative configurations and reference
   settings before comparing every force component and matched energy change.
   Apply the approved provisional [force/energy screens](phase-01-criteria-proposal-v0.3.md)
   where applicable; document reference convergence and explain all warnings.
   Earlier static passes retain their original scope and cannot be extended by
   assertion. Preserve and investigate the earlier PME and replay failures.
3. Test periodic imaging, cell scaling, neighbor lists and forces for each
   selected cell shape, including crossings and difficult configurations.
   Verify CPU and every selected GPU/PME combination on target hardware,
   recording precision, real device use and fallback. A skipped device test
   cannot satisfy a GPU gate.

**Exit:** coverage matrix has passing prospective reference and geometry
evidence for every selected path and system, with no unexplained
production-blocking warning. Missing Phase 3/4 models keep their applicable
rows and Phase 2 acceptance open.

### 3. Qualify integration, pressure and restart — open

1. Set and freeze system-specific conservation, accuracy, sampling and
   stability protocols, including timestep, constraint topology, thermostat
   degrees of freedom and difficult states. Keep per-step constraint history
   and independently check forces, energies and pressure/trial arithmetic.
2. For the selected pressure route, independently resolve the applicable
   virial, scaling and time-level conventions and test thermostat coupling,
   constraints and pressure feedback across longer interacting trajectories.
   Investigate the existing uninterrupted replay failure; a short local-step
   match does not erase it. The alternative molecular Monte Carlo route must
   establish its own ensemble validity. If legacy pressure is excluded, record
   how the selected configuration prevents its use; its historical failure
   remains visible and it is not qualified.
3. Extend split-versus-uninterrupted checkpoint tests to the selected settings
   and longer, representative trajectories: compare state, RNG streams,
   proposal counters and accepted/rejected moves, histories, outputs and
   restart boundaries. Test invalid checkpoints and interruption recovery.
   Existing short POPC/WALP split tests are a starting point, not long-run
   qualification.
4. Predeclare independent-replica ensemble comparisons, equilibration,
   stationarity, effective sample size and uncertainty criteria. Use the
   passing matched-water engineering result within its frozen scope; resolve
   inadequate sampling or disagreement instead of weakening limits after the
   fact. Repeat relevant checks after changes.

**Exit:** selected integrator, pressure route and restart pass their
prospective tests and intended-ensemble comparisons, with failures resolved
or explicitly excluded from the selected path; every-step constraints meet
the applicable frozen guard. This gate does not by itself close membrane
physics.

### 4. Establish a feasible measured execution path — open

1. Profile moving full POPC and WALP pressure-coupled runs, including pressure
   proposals, constraint checks, output and checkpoints. Establish repeatable
   baseline measurements on candidate target hardware. The isolated Ewald
   batching patch is a candidate: its short paired results and earlier
   contradictory timings do not establish a sustained speedup. Test it or
   other candidates without changing scientific defaults silently.
2. Validate each optimization using affected checks in gates 2 and 3, then
   benchmark paired, sufficiently long, minimally contended runs with actual
   device/fallback counters and resource limits. Measure throughput, memory,
   I/O, checkpoint cost, storage and variability for both systems. Do not
   extrapolate a fixed-cell GPU or 1 ps CPU result as qualified NPT throughput.
3. Produce a costed allocation for equilibration, the five 50 ns POPC
   replicas, WALP checks, failures/retries and analysis; state concurrency,
   queue time, storage and uncertainty. Record the target completion date only
   after the path and budget are measured and available. If no viable Gumol
   path exists, report the blocker and prepare an alternative-route proposal;
   a substitute requires its own validation and explicit scientific and user
   decisions and does not validate Gumol.

**Exit:** a validated target path and measured, feasible resource plan exist;
obtain authorization for any paid resources and the physical benchmark before
launching them. No numeric throughput target is asserted until the schedule,
hardware and allocation are decided.

### 5. Equilibrate and perform physical membrane benchmarks — open

1. Before collecting acceptance data, freeze starting structures, seeds,
   preparation, temperature, pressure and surface-tension conventions,
   sampling cadence, duration, observable definitions, stop rules and
   nonoverlapping windows. Define justified quantitative stationarity,
   effective sample size and uncertainty limits for temperature, volume,
   POPC area, thickness and lipid order; define WALP-specific structural
   references and peptide-footprint treatment. These missing criteria must be
   established prospectively, not inferred from the 1 ps pilot.
2. After gates 2–4 and required run authorization, run independently seeded
   POPC and WALP equilibration with verified checkpoints and monitor every
   constraint step. Apply the frozen sampling and stationarity criteria;
   retain all failures and report insufficient data as unresolved.
3. After separately documented POPC equilibration, run the planned five
   independent 50 ns analyzed POPC replicas at 303.15 K and apply the
   [approved planning screen](phase-01-criteria-proposal-v0.3.md) as written,
   including the 95% Student-t interval across replica means: its mean and
   both bounds must lie within 60–73 Å²/lipid, with half-width at most
   2 Å²/lipid. Account separately for equilibration and unsuccessful attempts.
   Complete the separately specified WALP and other membrane-observable
   comparisons. Area alone does not validate thickness, order, WALP or the
   study-temperature systems.

**Exit:** all applicable frozen equilibration, sampling and physical
comparisons pass with reproducible analysis and uncertainties; missing
reference criteria, incomplete replicas or nonstationarity remain open.

### 6. Close and hand off — open

1. Audit each original [Phase 2 task and acceptance gate](phase-02-engine-and-reference-validation.md)
   against the matrix, including actual study-model dependencies, intended
   paths and unresolved warnings. Verify evidence and re-run affected tests
   after the final candidate is frozen. Record any remaining limitation and
   the decision on whether it blocks the declared scope.
2. Produce a closure decision record identifying the selected revision and
   settings, each gate's evidence and outcomes, failed/superseded attempts,
   residual limitations and triggers for reopening. Update the phase and
   index statuses only after all applicable criteria pass. Do not select a
   reviewer during the build solely for this milestone: independent
   application validation follows completion under the build policy, and
   scientific review and the Phase 8 production go/no-go remain separate.

**Exit:** a traceable Phase 2 closure decision backed by all applicable
evidence, with independent application validation and production readiness
tracked under their existing policies. If a required result fails or is
unavailable, report Phase 2 as open rather than converting it to a pass.

## Deferred follow-up when resumed

1. Extend the [initial evidence matrix](phase-02-evidence-matrix-20261116.md)
   to all selected paths, move the required raw data to durable storage, and
   obtain the complete Phase 3/4 model inputs when available.
2. Extend the promoted constraint-order fix beyond its bounded water,
   branched-network and full POPC/WALP checks: qualify additional pressure and
   impulse conventions, restart boundaries, long ensembles and intended
   devices. Preserve the failed 2 fs comparisons and scoped passes.
3. Specify and execute a controlled moving-state performance comparison with
   bounded local resources, exact success criteria and failure handling;
   validate any optimization and repeat affected numerical checks.
4. Once target throughput and the equilibration/physical criteria are known,
   prepare a concrete allocation and seek the specific authorization needed
   for paid resources and the physical benchmark. Then execute the remaining
   gates, retain their results and make the closure decision.
