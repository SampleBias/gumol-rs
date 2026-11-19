# Phase 2 evidence matrix and candidate inventory — 16 November 2026

**Status: provisional; all acceptance rows remain open.** This inventory
supports the [closure plan](phase-02-closure-plan.md); it does not select a
production backend or change any acceptance criterion. The baseline Git HEAD
at the start of this audit was `08d7ff361fb42d30dc3d725964c6b651f31e1d57`.

## Recovered evidence

On this host, SHA-256 checks of the 14 November matched-water manifest
(`49a6224aca7917a6ec9ff3cc2364473bdad2205770a3490d91f2d8387c07583c`)
found all **66/66** recorded case outputs and all **197** recorded input paths
present. Of the input paths, 188 matched their historical hashes and nine
current simulation source files differed. All nine historical hashes match
their contents at the recorded source commit
`d2ac3c72cb7cbbdcd20cc2b676dc937ebe7ec489`; the later integrated-restart
commit changed those files. The old result remains evidence for its recorded
build, not automatic evidence for the current build. The retained historical
executable and reference-environment data were among the matching inputs.

The 15 November membrane-pilot manifest
(`06a37be4ff3fb64bb97132371de26ce485630efb345b9cf01212187dc9c9ffdf`)
had **180/180** recorded input hashes and **38/38** output hashes matching.
Both generated trees remain local ignored artifacts; presence and hashes on
this host do not establish a durable backup or authenticate their producer.
Preserve them and copy them to the agreed durable store before relying on
recovery elsewhere. The checks did not independently rerun the full analyses.

## Observed candidate, not production selection

The [1 ps membrane pilot protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/npt-membrane-pilot-v1.json)
and its [driver](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/npt-membrane-pilot.rs)
specify a local CPU, orthorhombic, 1 fs velocity-Verlet and hydrogen-bond
constraint path, seeded CSVR, semi-isotropic experimental molecular Monte
Carlo at 303.15 K and 1 bar, with four-step trial interval, two 500-step
segments and per-step constraint output. The imported Amber setup uses a
10 Å cutoff, PME with order 6, 0.5 Å spacing and requested accuracy `1e-9`,
unshifted LJ and dispersion correction. The actual frozen pilot seeds,
checkpoint/output cadence and input identities are in the linked protocol and
manifest. These settings are evidence for that pilot only.

The longer [water protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/matched-water-ensemble-protocol-v1.json)
uses isotropic molecular Metropolis, a 7 Å shifted LJ model without dispersion,
mass-weighted COM projection after every step, and both 1 and 2 fs. Its
independent OpenMM thermostat and barostat differ from Gumol's. Those
differences, the different source revision and the physical water/membrane
systems limit direct transfer of its result to the membrane candidate.

Production precision, hardware, backend, cell geometry, physical force-field
settings, thermostat/momentum convention, timestep and final reference
environments remain to be selected and frozen. The historical
pressure-feedback replay failed on a different experimental pressure route;
the Monte Carlo candidate still needs independent sampling and trajectory
qualification. A control of the current versus historical water executable is
recorded in the [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CURRENT_BUILD_WATER_CONTROL_20261116.md)
and [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CURRENT_BUILD_WATER_CONTROL_RESULT_20261116.md):
the 1 fs short control passed, while the 2 fs control failed at step 500.
The [repeat diagnostics](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/WATER_REPEAT_DIAGNOSTICS_RESULT_20261116.md)
also found within-executable variation at 2 fs and differences after the
first integration step. The cause and its relevance to production remain
unresolved. A [constraint-order fix](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/WATER_CONSTRAINT_ORDER_CANDIDATE_RESULT_20261116.md)
passed bounded water repeat and independent force screens and has been
promoted as a development change; it is not qualified for production ensembles.
Subsequent independent
[branched-system checks](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_BRANCH_REFERENCE_RESULT_20261116.md)
pass their NVE and pressure comparison limits, while synchronized 2 fs
saved-state geometry remains above the constraint guard. Initial
[full-membrane controls](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_MEMBRANE_PROGRESS_20261116.md)
passed for POPC and WALP on the bounded conditional-trial, trajectory and
rejected-proposal restart checks. Long-time sampling and other restart
boundaries remain open. A subsequent [accepted-proposal restart control](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ACCEPTED_RESTART_RESULT_20261116.md)
passed eight-step state and constraint limits for both membranes; it does not
directly audit full-system random streams or long trajectories. Separate [force-route pressure checks](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_MEMBRANE_PRESSURE_RESULT_20261116.md)
passed on one saved state per system; they do not qualify NPT ensembles.

## Coverage and dependencies

| Original Phase 2 task | Existing scoped evidence | Remaining closure work |
| --- | --- | --- |
| Select versioned backend and references | Pilot CPU settings and water reference versions recorded | Select and lock actual target paths, hardware, precision and independently reproducible environments. |
| Force-field import and conversions | Water and full POPC/WALP static audits and conditional comparisons | Audit all selected terms, complete study systems and SOD3 metal chemistry; resolve warnings. |
| Representative force and energy references | Prepared POPC/WALP and water checks | Prespecify independent additional states and apply numerical criteria for every intended model/path; retain prior failures. |
| Integrator, timestep, thermostat, constraints and ensemble | Water engineering screens and bounded membrane pilots | Test current candidate and intended settings over suitable interacting trajectories and independent sampling; justify time step and thermostat/momentum convention. |
| Constrained pressure and membrane route | Conditional trial checks; short molecular-MC pilots | Qualify the selected pressure route, pressure observables and intended ensembles; resolve or explicitly exclude failing pressure-feedback routes. |
| Experimental pressure convention and thermostat | Local-step pressure investigations | Extend applicable convention to intended force fields/topologies, timesteps and longer trajectories; do not treat the separate Monte Carlo path as validation of legacy feedback. |
| Cell, imaging and neighbor behavior | Targeted periodic and membrane checks | Cover each selected geometry and crossings, and reject unqualified shapes. |
| CPU/GPU/PME target paths | Separate short static and device-required cases | Freeze hardware/precision and demonstrate each selected path and actual device use without fallback. |
| Provenance, failures and repeats | Tracked protocols, recorded hashes, local outputs | Move required raw evidence to durable storage, freeze references and rerun checks affected by changes. |

## System and path coverage

These rows describe candidate coverage, not a production selection. The
linked protocols retain their own numerical limits and input identities; an
earlier pass does not automatically apply to a later source or setting.

| System and path | Scoped evidence | Open dependency |
| --- | --- | --- |
| Water, CPU molecular-MC, 1 and 2 fs | Three matched-momentum replicas per timestep passed historical engineering screens; short current-build checks and the ordering investigation are recorded above. | Qualify the final candidate and conventions over representative sampling; reconcile the 2 fs repeat and pressure-geometry failures for any route selected. |
| POPC, CPU molecular-MC, 1 fs | Conditional force/trial and one-state force-route pressure comparisons passed; eight-step rejected- and accepted-proposal restart controls passed. | Longer restart and ensemble qualification, equilibration, physical observables and a feasible execution path. |
| WALP23/POPC, CPU molecular-MC, 1 fs | The corresponding conditional, pressure and bounded restart controls passed. | Longer restart and ensemble qualification, WALP-specific references and criteria, equilibration and physical observables. |
| Membranes, GPU | Separate historical fixed-cell and static pressure/device checks exist. | Qualify the current moving pressure-coupled path, target device, precision, fallback behavior and restart with both systems. |
| Branched constraints, CPU pressure feedback, 1 and 2 fs | NVE and synchronized pressure numerical comparisons passed under their specified limits. | The 2 fs saved-geometry guard failed; that separate pressure-feedback path is not qualified by the molecular-MC controls. |
| SOD3 metal and CXCR4/membrane study models | Preparatory model work is tracked in Phases 3 and 4. | Complete model structures, topologies and relevant metal parameters; define and execute applicable force, integration and physical checks. |

The preliminary [local candidate record](phase-02-candidate-20261116.md),
[evidence package](phase-02-local-evidence-package-20261116.md), and
[compute assessment](phase-02-compute-assessment-20261116.md) document current
settings, recovery limits and hardware options. No row implies that unselected
cell shapes, alternate pressure routes or GPU paths are prevented by a
production configuration; that exclusion or qualification remains open.

The [Phase 3 SOD3 scaffold](phase-03-sod3-models.md) lacks a complete
topology and metal parameters; [Phase 4 CXCR4](phase-04-cxcr4-models.md) has
not yet produced the required complete receptor/membrane models. Actual-model
rows cannot pass until those inputs exist. Applicable equilibration,
WALP-specific criteria, feasible throughput, measured budget and the five
50 ns analyzed POPC replicas also remain open. Named reviewer selection remains
deferred under the [build policy](BUILD_VALIDATION_POLICY.md).
