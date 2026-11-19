# Phase 2 — Engine and independent reference validation

**Status:** Development complete under the [approved narrow scope](phase-02-development-closeout-decision-20261119.md); independent review and scientific validation deferred, original acceptance open · **Depends on:** Phase 1 criteria for each test · [Phase index](README.md)

Existing unit tests and small diagnostics provide a starting point, not
validation of the prepared proteins, force fields or production settings.
The [remaining-work inventory](phase-02-remaining-work.md) groups the open
engine and acceptance work and notes the dependencies on concurrent Phase 3
model preparation. The [closure plan](phase-02-closure-plan.md) orders the
remaining gates and their evidence requirements.

## Development progress

- [x] Audit the retained water and membrane pilot input/output hashes and
  investigate short water reproducibility after restart integration. The
  current-vs-historical 2 fs comparison failed; repeated runs of each same
  binary also failed that limit. An isolated sorted-constraint candidate
  passed bounded water repeats, ten independent static water force/energy
  comparisons and 276 simulation-library tests (one ignored). The ordering
  change was subsequently promoted with focused tests; ensemble and
  production qualification remain open. See the [evidence matrix](phase-02-evidence-matrix-20261116.md)
  and [candidate result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/WATER_CONSTRAINT_ORDER_CANDIDATE_RESULT_20261116.md).
- [x] Compare the isolated ordering candidate with independent branched-water
  dynamics and pressure references, and repeat bounded full POPC and WALP
  conditional-trial, trajectory and rejected-proposal restart checks. The
  synthetic synchronized pressure path still exceeds the 2 fs saved-geometry
  guard. The [branch result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_BRANCH_REFERENCE_RESULT_20261116.md)
  and [membrane result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_MEMBRANE_PROGRESS_20261116.md)
  retain these limits; the change and Phase 2 remain unqualified for longer
  trajectories and production ensembles. A separate [force-route pressure
  comparison](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CONSTRAINT_ORDER_MEMBRANE_PRESSURE_RESULT_20261116.md)
  passed for one saved state per membrane.
- [x] Replace the Ewald/PME GPU correction's all-pairs scan with complete,
  ordered bonded-exception candidates. Custom and molecule-wide restrictions
  retain the dense fallback. Candidate completeness, rings and overrides pass;
  host corrections match the dense energy, force and virial exactly. The
  required-device suite passes 20 tests. On the same prepared WALP input,
  GPU MD decreases from 25.66 to 2.13 s/step (12.02x); all 18 device evaluations
  per channel succeed, and final forces differ from the baseline by at most
  1.96e-6 kJ/mol/nm. See the
  [performance result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/sparse-coulomb-performance-result.json).
  The ten-step measurement changes no force formula or scientific default;
  long physical runs remain unaccepted and expensive.
- [x] Compare two full POPC states, including the accepted preparation's
  ten-step endpoint, with double-precision GROMACS using the original source
  topology. All 195,072 native force components pass; reference mesh
  convergence also passes. The energy-change error is 0.0141 kJ/mol against
  a 0.3918 limit. See the
  [prepared-state reference](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/prepared-popc-reference-result.json).
  These are two related fixed-cell configurations. WALP prepared-state
  references, constrained pressure, sampling and physical membrane observables
  remain separate gates.
- [x] Complete the longer water ensemble investigation: three seeds at each
  of 1 and 2 fs, 5 ps warmup and 20 ps analyzed per engine/case. All 112,500
  completed Gumol steps satisfy the geometry limit and all 30 independent
  saved force/energy checkpoints pass. **Ensemble equivalence is unresolved
  at both timesteps**: volume ESS/intervals, a 1 fs temperature stationarity
  screen and 2 fs temperature/energy intervals miss the frozen criteria.
  The [continuation summary](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/continuation-summary.json)
  links the full statistics, original reference timeout and independently
  preflighted reference-grid follow-up. Lennard--Jones energy shifting is an
  explicit new Amber option with unchanged default forces/settings; this
  shifted, tail-free water model does not select Lipid21 membrane settings.
- [x] Reconstruct and audit a fresh 30,976-atom WALP23/POPC assembly from the
  pinned full POPC source and cleaned peptide. Masses, charges, exceptions,
  nonbonded and bonded parameters and placement/contact checks pass; see the
  [assembly report](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-assembly-result.json).
  Fixed-cell preparation preserves the memory and wall-limit failures and
  uses separate prospective resource follow-ups. Geometry/force screening,
  independent prepared-state comparisons, heating and equilibration remain
  separate gates; assembly alone accepts none of them.
- [x] Obtain a zero-restraint WALP23/POPC constrained-minimization checkpoint
  after retaining its unresolved coarse-grid preparation. All 24,867
  distance targets pass serialization checks; contacts and original tangent
  force limits also pass a separate finer PME evaluation (maximum atom norm
  75.78, maximum residue RMS 24.59 kJ/mol/nm). See the
  [preparation result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-minimization-result.json).
  A tighter optimizer tolerance changes convergence work, not acceptance
  limits. This is a minimized engineering checkpoint; independent force-field
  validation, heating, equilibration and physical observables remain open.
- [x] Obtain a full 32,512-atom POPC constrained-minimization checkpoint with
  all 25,856 serialized distances and contact/force bounds passing. Earlier
  local-force failures remain retained. A separate continuous-energy
  optimization follow-up verifies raw-force preservation before using shifted
  normal LJ energies only for fixed-cell minimization. It restores original
  normal LJ parameters and dispersion correction before screening the saved
  coordinates at the finer mesh; maximum atom force is 65.94 and maximum
  residue RMS 9.74 kJ/mol/nm. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/popc-minimization-result.json)
  and [prospective protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-continuous-optimizer-followup-v1.json)
  distinguish optimizer energy from the final model. This does not change
  scientific defaults or establish membrane equilibration/acceptance.
  A [serialized model audit](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/popc-final-model-restoration-audit.json)
  confirms exact source particle parameters and all 110,720 exceptions, with
  dispersion restored and the optimizer LJ force removed.
- [x] Complete ten fixed-cell 1 fs CPU steps from the accepted pure POPC
  geometry checkpoint, after all preparation workers close. All 25,856
  constraints pass every step; mean cost is 3.81 s/step with one CPU thread.
  See the [CPU capacity result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/popc-cpu-capacity-result.json).
  Backend consistency is explicitly unassessed in this CPU-only follow-up;
  the separate earlier full POPC static GPU check and WALP GPU trajectory
  retain their own evidence. No long physical benchmark follows from ten
  fixed-cell steps.
- [x] Measure full POPC static CPU/GPU cost and ten fixed-cell 1 fs steps of
  minimized WALP23/POPC on each backend. Backend force/energy consistency and
  completed-step geometry pass; the GPU records 18 pair and Coulomb
  evaluations without fallback. See the
  [WALP capacity result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-capacity-result.json)
  and [host-load correction](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/capacity-host-load-correction.json).
  CPU MD averaged 3.96 s/step (partly overlapping preparation); GPU MD
  averaged 25.66 s/step after preparation workers closed. These are ten-step,
  one-thread measurements with uncontrolled desktop load, no pressure coupling
  or trajectory I/O. The resulting long-run extrapolations are illustrative,
  not an approved allocation. A quadratic host Coulomb correction pass is a
  [profiling candidate](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-performance-followup.json);
  its actual share of runtime has not been measured.
- [x] Implement the user-approved 9 Nov build continuation's reproducible
  engineering profile, fresh XML-to-Amber rigid-TIP3P preparation, and a
  completed-step constraint history. The history checks all active distances
  after the integrator, thermostat and controls, requires consecutive steps,
  records targets and synchronizes a completed file. The CLI rejects sampled
  histories and preserves output files under `--validate`. See the
  [build evidence](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/build-summary.json).
- [x] Run two fresh 5,000-step constrained NVE checks at 1 and 2 fs, retaining
  every completed-step constraint measurement. All 11 independent XML/OpenMM
  force checkpoints per case and the original cutoff-corrected energy screens
  pass. This is 5 and 10 ps of one water preparation, not long-time or pressure
  validation. See the [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/nve-verified-history.json).
- [x] Add explicit experimental molecular Monte Carlo pressure trials to
  velocity Verlet/CSVR, preserving internal distances and refreshing force
  caches after accepted moves. Prospective 1,000-step water checks at both
  timesteps pass independent trial-energy, force and Metropolis-decision
  comparisons. Required-device follow-ups each record 1,079 pair and Coulomb
  GPU evaluations on a GTX 1050 Ti with no fallback or device error. A first
  attempt failed CUDA initialization under the CPU address-space limit; the
  separately specified GPU resource follow-up preserves that failure. See the
  [CPU result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/molecular-mc-cpu.json),
  [GPU result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/molecular-mc-gpu.json)
  and [initial failure](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/molecular-mc-gpu-cpu-limit-failure.json).
  The candidate remains opt-in and experimental. Conditional trial checks and
  a two-seed ideal-gas regression do not validate an interacting NPT ensemble,
  membranes, production settings or restart. Original legacy-barostat and
  uninterrupted-replay failures remain open.

- [x] Predeclare a four-configuration neutral bonded fixture and compare
  Gumol's CPU force components and energy changes with pinned double-precision
  GROMACS under the approved engineering limits. All 60 force checks and nine
  energy-change checks passed. The [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BONDED_FORCE_PROTOCOL.md)
  and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/bonded-force-reference.json)
  record the inputs, reference version, commands, values and limitations.
- [x] Test that the comparison rejects non-finite values, missing or wrongly
  shaped data, mismatched energy labels/units and discrepancies above the
  limit. An [initial observation](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/bonded-force-initial.json)
  is retained; the repeated check added explicit energy-label validation.
- [x] Compare neutral Amber Lennard-Jones import with pinned double-precision
  GROMACS across four configurations and two 1–4 scaling factors. All 144
  force components and six energy changes passed. The force-component RMS
  error was `2.86e-7 kJ/mol/nm`; the largest was `1.53e-6` (SCNB 2, frame 2,
  zero-based atom 1, y). The largest energy-change error was `1.38e-10 kJ/mol`.
  Deliberately incorrect 1–4 scaling and a missing explicit exclusion caused
  12 and six force-component failures, respectively. The predeclared
  [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_LJ_PROTOCOL.md),
  [initial result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-lj-initial.json),
  and [repeated result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-lj-reference.json)
  preserve the inputs, settings, source pins, checks and limitations.
- [x] Compare Amber charge conversion and direct Ewald for two oppositely
  charged particles across four configurations against pinned double-precision
  GROMACS. All 24 force components and three energy changes passed, and the
  deliberately halved-charge control was detected. Force-component RMS error
  was `6.71e-4 kJ/mol/nm`; the largest was `1.49e-3` (frame 2, zero-based
  atom 0, x). The largest energy-change error was `2.29e-5 kJ/mol`. The
  [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PROTOCOL.md),
  [setup failure](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_SETUP.md)
  and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-reference.json)
  document the precise setup and comparison.
- [x] Compare direct-Ewald Amber electrostatic exclusions and two 1–4 scaling
  factors across four configurations of a synthetic charged six-atom system.
  All 144 force components and six energy changes passed against pinned
  GROMACS. The force-component RMS error was `2.15e-3 kJ/mol/nm`; the largest
  was `6.14e-3` (SCEE 1.2, frame 0, zero-based atom 3, x). The largest energy
  change error was `1.41e-4 kJ/mol`. Wrong scaling and a missing 1–5 exclusion
  produced 12 and six failing force components, respectively. See the
  [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PAIRS_PROTOCOL.md)
  and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-pairs-reference.json).
- [x] Repair the identified out-of-cutoff electrostatic exception defect and
  check the targeted synthetic cases. Energy, forces and atomic virial passed
  analytic and finite-difference checks for direct Ewald and PME, including
  neighbor-list selection. Two device-required Ewald and PME checks passed on
  a GTX 1650. The original GROMACS test was rejected, so it is not a numerical
  reference pass. The [failure record](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_OUTSIDE_FAILURE.md)
  and [repair result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/EWALD_EXCEPTION_REPAIR_RESULT.md)
  preserve the observations, commands, scope and remaining limits.
- [x] Add and exercise the approved per-step `1e-4` relative-distance guard
  after constrained position projection. It covers SHAKE bonds and all three
  water distances, detects non-finite values and handles periodic images.
  The [protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_MONITOR_PROTOCOL.md)
  and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_MONITOR_RESULT.md)
  record the checks. The 9 Nov completed-step history above now provides
  persistence for this constrained MD path; independent validation of the
  completed application remains open.
- [x] Build an opt-in fixed-cell constraint-impulse diagnostic and compare it
  with independent dense references for rotating and force-driven synthetic
  cases. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_IMPULSE_RESULT.md)
  records its scope and limitations. A subsequent [single-step pressure investigation](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_PRESSURE_SYNC_RESULT.md)
  met prespecified investigation limits on a reused SETTLE/LJ state at three
  timesteps; it does not validate pressure coupling or variable cells.
- [x] Repair constraint directions when periodic cells scale, and test
  equivalent images across x, y and z and an independent three-site projection.
  Add an opt-in variable-cell impulse and pressure timing trace without changing
  pressure feedback. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CELL_SCALE_IMAGE_RESULT.md)
  records the original failure, fix, controls and limits.
- [x] Perform a prospective matched-time constrained barostat comparison with
  pinned GROMACS and test a separate experimental feedback hypothesis on a
  held-out water. Both comparisons **failed** their predeclared criteria; the
  feedback candidate was withdrawn. See the [timing result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_TIME_SYNC_RESULT.md)
  and [held-out result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_FEEDBACK_RESULT.md).
- [x] Identify the saved coordinate stage for the pinned reference's tested
  modular velocity-Verlet path with a moving three-dimensional water control.
  A post-hoc projection of the earlier failed frames also aligns their
  coordinates, but does not validate pressure or reverse the original failure.
  See the [output-phase result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_OUTPUT_PHASE_RESULT.md).
- [x] Compare a reused force-free rotating water's fixed-cell pressure with an
  independent rigid-body calculation, GROMACS and Gumol's opt-in
  constraint-impulse diagnostic. All targeted component checks and the
  omitted-virial sensitivity control pass; see the [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/ROTATING_WATER_PRESSURE_RESULT.md).
  This does not validate variable-cell feedback.
- [x] Check the existing variable-cell trace against an independent dense
  moving, force-driven SETTLE/LJ calculation. Test a scaling-impulse pressure
  difference hypothesis against paired GROMACS runs, including a predeclared
  three-step held-out geometry. The targeted checks pass; the [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SCALED_FORCE_PRESSURE_RESULT.md)
  explains why a paired reference-engine difference does not validate a full
  Gumol barostat pressure or replace the earlier failed comparison.
- [x] Build a separate synchronized Rust-only experimental pressure sequence
  and prospectively compare a new moving, force-driven synthetic trajectory
  with GROMACS at 1 and 2 fs. Coordinates, velocities, forces, cell and
  absolute pressure pass the targeted checks. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_BAROSTAT_PROTOTYPE_RESULT.md)
  records the convention, safeguards, evidence and narrow scope.
- [x] Extend the prototype to 100-step force-driven water and constrained-dimer
  comparisons. Investigate a failed deterministic thermostat comparison and
  test an explicitly reference-bounded variant on a second geometry. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_LONG_THERMOSTAT_RESULT.md)
  retains the failure and documents why these short Berendsen diagnostics do
  not validate production sampling.
- [x] Prepare and test an offline numeric POPC area screen using the approved
  provisional planning criteria. The [screen result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/POPC_AREA_SCREEN_RESULT.md)
  uses synthetic data only and does not pass the membrane gate.
- [x] Compare two interacting constrained dimers crossing different periodic
  boundaries against the pinned double-precision GROMACS reference every step
  at 1 and 2 fs. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_MULTI_CROSSING_RESULT.md)
  is a short diagnostic of the experimental barostat, not a membrane or
  production-ensemble validation.
- [x] Connect verified fixed-cell trajectory vectors to the provisional POPC
  numeric screen and test real short captures, corruption and screening limits.
  The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VERIFIED_CELL_EXPORT_RESULT.md)
  records the current integrity model and why this cannot yet screen the
  required pressure-coupled trajectories.
- [x] Rerun the existing CSVR ideal-gas kinetic-energy distribution regression
  across three seeds and three unconstrained system sizes. It passed; this is
  a limited regression, not validation of constrained production dynamics,
  reference-engine agreement, or membrane sampling.
- [x] Record and verify every frame of a short synthetic variable-cell
  research trajectory, with corruption and publication-failure tests. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VARIABLE_CELL_RESEARCH_RESULT.md)
  is separate from the fixed-cell isolated-run and POPC analysis formats.
- [x] Compare constrained CSVR one-step kinetic-energy moments with a
  prospective analytical reference. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_CONSTRAINED_RESULT.md)
  does not validate a pressure-coupled or membrane ensemble.
- [x] Compare constrained CSVR kinetic-energy distributions across five
  seeds with pinned GROMACS and an analytical reference. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_MULTISEED_GROMACS_RESULT.md)
  covers a force-free fixed-cell fixture only; pressure coupling and membrane
  sampling remain unvalidated.
- [x] Define and exercise a versioned isolated variable-cell *research*
  analysis record. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/VARIABLE_CELL_OFFLINE_V1_RESULT.md)
  covers synthetic box area; it is not the Amber offline-analysis format and
  does not validate lipid observables or a production workflow.
- [x] Implement an explicitly experimental controlled variable-cell Amber
  capture and connect its versioned trajectory to stored-coordinate offline
  analysis. Per-frame cells are checked against the captured cell trace; the
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_VARIABLE_CELL_RESULT.md)
  records the bounds, failure tests and outstanding physical validation.
- [x] Compare constrained CSVR kinetic-energy sampling on interacting dimers
  across five seeds with pinned GROMACS. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CSVR_INTERACTING_GROMACS_RESULT.md)
  is a fixed-cell kinetic marginal, not variable-cell or membrane validation.
- [x] Compare the experimental constrained CSVR and variable-cell sequence
  with the pinned reference on short synthetic ensembles. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_VARIABLE_CELL_RESULT.md)
  retains an initial 2 fs velocity failure and a passing larger-seed follow-up;
  neither establishes production ensemble validity.
- [x] Check conditional one-step thermostat and pressure timing on a moving
  constrained water and LJ probe against pinned GROMACS. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_WATER_PHASE_RESULT.md)
  uses a scale fitted from the same reference step and does not resolve the
  earlier ensemble failure or validate production sampling.
- [x] Audit whether a one-step index offset of the previously failed legacy
  barostat trace removes its discrepancies. The [post-hoc result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/LEGACY_BAROSTAT_ALIGNMENT_RESULT.md)
  compares different physical times and does not validate a repair; the
  existing barostat mismatch remains open.
- [x] Test a start-of-step scaling candidate against fresh matched-time,
  force-driven constrained-water references. The [candidate failed](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/LEGACY_START_SCALE_RESULT.md)
  the position, cell and force limits at both timesteps despite improvements;
  it was tested in a temporary source copy and the legacy mismatch remains open.
- [x] Separate candidate constraint-impulse feedback and coordinate-scaling
  order in a four-arm synthetic comparison. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/BAROSTAT_FACTORIAL_RESULT.md)
  shows that each switch affects agreement in the tested fixture; it does not
  establish a legacy-barostat repair or validate membrane dynamics.
- [x] Repeat the four-arm comparison on new interacting constrained dimers
  crossing periodic boundaries in two orthorhombic cells. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/BAROSTAT_FACTORIAL_MULTICELL_RESULT.md)
  includes positive-control reference pressure, crossing and initial
  volume-scaling checks; production and membrane gates remain open.
- [x] Reconstruct interacting-dimer constraint impulses independently from
  GROMACS states and compare 1,000-step variable-cell trajectories in two new
  geometries. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/DIMER_PRESSURE_LONG_RESULT.md)
  passes the targeted checks but does not validate long-time ensemble
  sampling, the legacy barostat or membrane behavior.
- [x] Run a targeted multiseed CSVR/variable-cell comparison and larger
  replication after the earlier 2 fs velocity failures. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_MULTISEED_TARGETED_RESULT.md)
  retains a new failed point-estimate comparison and a passing targeted
  interval replication; the differing outcomes and production gates remain open.
- [x] Compare new and historical seed batches with an analytical force-free
  CSVR kinetic-energy distribution. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CSVR_SEED_BATCH_ANALYTICAL_RESULT.md)
  passes the targeted checks and records a post-hoc same-seed association;
  it does not establish independent streams or validate the production ensemble.
- [x] Export verified experimental variable-cell vectors in a separate
  versioned format and connect them to the provisional POPC numeric adapter.
  The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VARIABLE_CELL_EXPORT_V2_RESULT.md)
  records real short-capture and synthetic checks, not a membrane gate.
- [x] Prepare a separately versioned, larger bounded variable-cell capture
  and verified cell export for engineering smoke tests. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_SCALABLE_SMOKE_RESULT.md)
  covers synthetic systems only; the later POPC capture is documented below.
- [x] Prepare and record a short, bounded POPC/water engineering capture.
  The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_PATCH_SMOKE_RESULT.md)
  verifies file integrity and documents a severe final constraint-geometry
  distortion and an unresolved static nonbonded discrepancy. The fixture and
  trajectory have not passed physical membrane validation.
- [x] Investigate elongated-cell reciprocal truncation and post-scaling
  constraint projection using matched references. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/ELONGATED_EWALD_PROJECTION_RESULT.md)
  isolates the tested effects but records failed candidate checks; no solver
  or pressure-coupling fix is accepted, and the membrane gates remain open.
- [x] Test synthetic Ewald axis permutations and specify a complete proposed
  post-scaling impulse convention. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/EWALD_AXIS_AND_CONVENTION_RESULT.md)
  records orientation-dependent Ewald failures and dimer identity checks; the
  convention, membrane validation and study production remain open.
- [x] Test symmetric Ewald enumeration on held-out cells and derive a small
  full-step dimer/water pressure reference. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/SYMMETRIC_EWALD_FULLSTEP_RESULT.md)
  records a default-accuracy Ewald failure, an exact-energy regression and a
  small water-reference bond failure; no production fix is accepted.
- [x] Test a revised reciprocal rule and a precision-aware, independently
  solved water projection. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/RECIPROCAL_RULE_WATER_PRECISION_RESULT.md)
  passes the prospective six-charge and water calculations, but records a
  default-accuracy failure on a supplementary POPC state and three existing
  Ewald-test failures in the isolated candidate. A follow-up exposes material
  OpenMM CPU/Reference differences, while confirming the default failure
  against a converged Reference calculation. No production fix is accepted.
- [x] Separate the observed POPC Ewald errors, test a stronger research-only
  rule on new static cases, and audit the three candidate test failures. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/EWALD_REVISED_RULE_RESULT.md)
  identifies the screened real-space shell as the main alpha-dependent effect
  in the tested state and records passing related-POPC and synthetic checks.
  Original regression failures remain recorded; adapted tests pass only in a
  separate research tree. Production acceptance and Phase 2 remain open.
- [x] Measure the revised Ewald candidate under bounded resources on a reused
  POPC state. Both initial runs met the time and RSS limits but failed the
  exact-output hash requirement. A separately specified numerical follow-up
  passed its narrow repeatability and reference checks; the original failure
  remains. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/EWALD_RESOURCE_PROBE_RESULT.md)
  records measurements and limits. Study-scale resources and scientific
  validation remain open.
- [x] Investigate charged Ewald energy and diagonal virial against OpenMM and
  test a uniform-background research candidate. A held-out synthetic direct
  Ewald check and device-required Ewald/PME interface checks passed. The
  order-4 PME comparison failed; separate higher-order synthetic checks
  passed. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CHARGED_EWALD_PME_RESULT.md)
  preserves failures, scope and limitations. Neither candidate is integrated
  into production, and representative and ensemble validation remain open.
- [x] Compare a research-only order-6 Amber PME import against GROMACS and
  OpenMM on the synthetic exclusion and scaled-pair fixture, and against OpenMM
  on three related cropped POPC snapshots. A device-required imported-pair
  interface test also passed. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/PME_AMBER_IMPORT_RESULT.md)
  records the settings, controls and limits. The production importer remains
  unchanged; larger independent systems, pressure and membrane gates remain open.
- [x] Audit affine-strain cutoff crossings in the reused POPC snapshot before
  using energy differences as a virial reference. The [audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/popc-strain-cutoff-audit.json)
  found hundreds of active pairs crossing the cutoff at the tested strain
  sizes; it does not calculate the associated energy jumps or validate virial.
- [x] Expose an explicit bounded Amber PME interpolation order without changing
  its default, and compare the actual repository path on the related POPC
  states. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/PME_CONFIGURED_ROOT_RESULT.md)
  records an accuracy-1e-5 failure and separate passing 1e-9 and 1e-10
  follow-ups. Neither validates production pressure or membrane behavior.
- [x] Investigate a pressure-coupled sequence with chain and branched
  constraints, then isolate the branched projection failure against a
  high-precision solver and mass controls. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/COUPLED_CONSTRAINT_PRESSURE_RESULT.md)
  preserves the failed and incomplete trajectory comparison. The projection
  arithmetic checks pass but the physical pressure convention, barostat and
  longer trajectories remain unvalidated.
- [x] Compare a heavy-center, three-hydrogen branch over 2,000 synthetic
  steps at 1 and 2 fs in fixed and scaled cells. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/HYDROGEN_BRANCH_LONG_RESULT.md)
  passes the prescribed projection comparisons, with one position maximum
  close to its limit. It uses a shared research pressure formula, not an
  actual Gumol trajectory, and does not close any production pressure gate.
- [x] Compare actual Gumol fixed-cell constrained NVE dynamics with an
  independently integrated OpenMM Reference on a small interacting
  hydrogen-branch system. All four 2,000-step cases met the specified
  position, velocity, force, energy, bond and drift limits. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/HYDROGEN_BRANCH_GUMOL_NVE_RESULT.md)
  documents its narrow scope; production ensemble, thermostat, pressure and
  membrane gates remain open.
- [x] Compare experimental pressure timing for a three-hydrogen branch
  against double-precision GROMACS and add an opt-in monitor for saved
  postscale constraint geometry. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/HYDROGEN_BRANCH_GMX_PRESSURE_RESULT.md)
  records matched pressure comparisons but also a 2 fs saved-bond error
  beyond the existing monitor tolerance. Pressure, geometry, thermostat and
  production-ensemble gates remain open.
- [x] Add an opt-in experimental molecular-scaling pressure path and compare
  small synthetic systems against OpenMM pressure, geometry and integrated
  constraints, including 3,000-step thermostat-timing cases. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/MOLECULAR_BAROSTAT_RESULT.md)
  retains the initial failures and follow-up limits. Representative systems,
  ensemble sampling, force-field and membrane validation remain open.
- [x] Exercise one bounded CPU step of the molecular-scaling candidate on the
  retained cropped POPC Amber fixture. The [compatibility result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_MOLECULAR_COMPATIBILITY_RESULT.md)
  records finite outputs and resource use; it does not validate pressure,
  membrane behavior or the fixture's physical preparation.
- [x] Compare energies and forces at the prepared post-constraint coordinates
  of three related cropped POPC snapshots against converged OpenMM Reference
  direct Ewald. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_POSTCONSTRAINT_REFERENCE_RESULT.md)
  passes those static limits but uses the same Amber topology and does not
  establish independent conversion, pressure or membrane validation.
- [x] Audit molecular-centroid finite-strain cutoff crossings on those three
  saved states. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_MOLECULAR_STRAIN_AUDIT_RESULT.md)
  finds crossings down to 1e-7 strain in two states and no endpoint crossings
  at 1e-8; the audit itself does not establish pressure convergence.
- [x] Compare all three diagonal molecular pressures on one post-constraint
  cropped POPC state with an OpenMM Reference finite-strain calculation,
  including single-sided cutoff checks and two strain sizes. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_MOLECULAR_PRESSURE_REFERENCE_RESULT.md)
  passes its static criteria but does not validate equilibrated membrane
  dynamics, independent parameter conversion or production sampling.
- [x] Test smaller strain sizes on two related cropped POPC states. The
  [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_RELATED_PRESSURE_FOLLOWUP_RESULT.md)
  records three failed component checks and a separately tested correction
  strategy; the failed pressure comparisons remain open.
- [x] Compare molecular pressures on all three related cropped POPC states
  using a baseline-aware cutoff correction, and check the optimized pair
  enumeration exhaustively on one state. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_BASELINE_CUTOFF_PRESSURE_RESULT.md)
  passes its post-hoc static criteria without erasing the small-strain
  failures; independent conversion and membrane/ensemble validation remain open.
- [x] Compare the corrected molecular pressure on one cropped POPC state at
  two OpenMM Ewald accuracies. The [sensitivity result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_PRESSURE_EWALD_CONVERGENCE_RESULT.md)
  passes its three component checks for that state and strain; broader
  Ewald convergence and membrane validation remain open.

These are small static fixtures. The Amber LJ check covers a single LJ type,
exclusions and two 1–4 scales; the direct-Ewald checks cover charge conversion
and a single charged pattern with exclusions and two 1–4 scales. The repair
tests cover specific PME and GPU exception cases. They do not validate the
full PME mesh, water, constraints, pressure, realistic systems, or independent
validation of the completed application. The broader Phase 2 tasks remain open.

Recent follow-ups add an [independent XML-to-Amber protein/water comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VILLIN_XML_AMBER_RESULT.md)
and [constrained-thermostat safeguards](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/THERMOSTAT_DEGREES_RESULT.md).
A [bounded POPC GPU pressure/thermostat check](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_GPU_THERMOSTAT_RESULT.md)
also records a corrected initialization and a duplicate-virial optimization.
The full Lipid21 POPC source topology has since passed static CPU and GPU
force checks against a [converged GROMACS reference](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_SOURCE_GROMACS_RESULT.md),
after retaining a failed coarser-mesh convergence check.
A capped WALP23 scaffold and its separate [water-only CPU/GPU force check](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_WATER_REFERENCE_RESULT.md)
are available for subsequent membrane preparation; they do not pass the
WALP23-in-POPC gate.
An exploratory WALP23/POPC assembly subsequently passed a [static CPU/GPU
comparison and bonded-term audit](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_POPC_STATIC_RESULT.md)
after a failed exception export was repaired. The single static comparison
used an unminimized state. A subsequent bounded [restrained preparation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_POPC_PREPARATION_RESULT.md)
passed coarse screens, not minimizer convergence, membrane equilibration or
production-ensemble validation. A later audit found the preparation's OpenMM
system omitted water H–H constraints, so its restart is not accepted as a
rigid-water preparation.
The corrected [rigid-water diagnostic checkpoint](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_RIGID_WATER_RESULT.md)
passes serialized constraint geometry only; two corrected cleanup attempts
failed their raw-force screen. A [full POPC GPU step and source-topology
pressure comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/FULL_POPC_PRESSURE_RESULT.md)
passed on one state, with a normal-axis finite-strain cross-check. These do
not establish longer trajectories or physical membrane behavior.
Subsequent [interacting TIP3P trajectories](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine/TIP3P_TRAJECTORY_RESULT.md)
failed the independent replay limits at 1 and 2 fs despite passing sampled
same-state checks and GPU/CPU agreement. A failure-driven finer-mesh follow-up
also failed uninterrupted replay, while independently reconstructed local
steps passed at both timesteps.
Separate [fixed-volume TIP3P trajectories](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine/TIP3P_NVE_RESULT.md)
passed sampled energy and independent force checks over 5 and 10 ps; the
pressure-coupled replay failures remain open.
These remain development checks; the acceptance gates below are still open.

## Tasks

- [x] Compare prepared full WALP23/POPC and pure POPC forces and eight
  conditional semiisotropic molecular Monte Carlo trials per system against
  independently constructed, mesh-converged double-precision references.
  The [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-conditional-reference-result.json)
  passes original force, energy-change, trial-weight and decision limits on
  both lateral and normal moves, including rejection restoration. Initial
  reference-convergence failures remain retained. This covers conditional
  trial arithmetic; virial, long-ensemble and physical membrane acceptance
  remain open. Later water and membrane-pilot outcomes are recorded in the
  [closure plan](phase-02-closure-plan.md).
- [ ] Select and version the intended production backend, build features,
  precision, hardware classes and reference engines. Record an independent,
  reproducible environment and reviewed, predeclared tolerances.
- [ ] Audit the exact force-field import and conversions for all planned
  components, including atom mapping, units, exclusions, 1–4 pairs, water,
  bonded and metal terms, electrostatics, dispersion and constraints.
- [ ] Compare energies and force components on multiple representative,
  independent configurations against an independently configured reference;
  investigate warnings and do not reuse shared conversion errors as agreement.
- [ ] Validate the chosen timestep, integrator, thermostats, constraints and
  numerical stability against declared accuracy and conservation criteria,
  including difficult configurations and the intended production ensembles.
- [ ] Resolve constrained-pressure virial, barostat scaling and timing for any
  pressure-coupled constrained stages. Validate the chosen membrane route with
  POPC and WALP23 reference checks and prespecified observables. If a different
  route is proposed, apply the alternative-route rule in the [index](README.md).
- [ ] Extend the experimental pressure time convention to additional force
  fields, constraint topologies, timesteps and longer trajectories; compare
  representative pressure-coupled systems independently. Validate thermostat
  integration and membrane behavior before connecting a validated convention
  to production feedback. The existing barostats' earlier failure remains open.
- [ ] Validate periodic-cell geometry, imaging and force/neighbor behavior for
  every cell shape and observable actually used, including triclinic cases if
  selected. Reject or avoid unsupported geometries with a reviewed rationale.
- [ ] Test CPU and each intended GPU/PME path separately on the target host,
  including actual device use, fallback, precision and agreement; do not count
  a skipped or CPU fallback test as GPU validation.
- [ ] Record commands, inputs, versions, exact tolerances, results, failures and
  limitations; repeat affected checks after relevant settings or code change.

## Acceptance gate

- [ ] Relevant independent reference comparisons pass their prospective
  criteria for all chosen engines, geometries, ensembles and system types, with
  no unresolved force-field or production-blocking warnings.
- [ ] Record development comparison evidence and unresolved simulation and
  membrane limitations. Reviewer selection is deferred throughout the build;
  independent application validation is performed after completion under the
  [build policy](BUILD_VALIDATION_POLICY.md). An alternative backend requires
  its own validation and an explicit decision; it does not validate Gumol.

**Evidence / decision links:** [Bonded reference protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BONDED_FORCE_PROTOCOL.md)
and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/bonded-force-reference.json);
[Amber LJ protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_LJ_PROTOCOL.md)
and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-lj-reference.json);
[Amber Ewald protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PROTOCOL.md)
and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-reference.json);
[Ewald pairs protocol](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/AMBER_EWALD_PAIRS_PROTOCOL.md)
and [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/amber-ewald-pairs-reference.json);
[pressure time-level audit](phase-02-pressure-time-level-audit.md).

**Owner:** Not yet assigned. **Reviewer selection:** Deferred.

**Blockers:** Constraint virial/timing, membrane validation, study-scale
electrostatics and force-field comparison remain open in the
[gate ledger](../FINAL_PUSH_GATE_LEDGER.md).
