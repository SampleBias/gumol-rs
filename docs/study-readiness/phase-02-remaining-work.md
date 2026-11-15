# Phase 2 remaining work and dependencies

**Working inventory, 9 Nov 2026.** Phase 2 remains in progress; the
[phase plan](phase-02-engine-and-reference-validation.md) is authoritative
for its tasks and acceptance gates. The checked items there describe
development investigations, not completion of the broader gates. Phase 3
development is proceeding concurrently; acceptance still depends on the
applicable Phase 2 checks. No reviewer selection is needed during the build
under the [build policy](BUILD_VALIDATION_POLICY.md).

## Immediate engine work

**12 Nov matched-momentum ensemble:** The new native and OpenMM water
diagnostics both remove center-of-mass velocity after every step and use 681
internal degrees of freedom. Both short timestep pilots passed force,
constraint and momentum checks. The pilot measured indicative pressure
trial/no-trial loop-time ratios of 1.023 at 1 fs and 1.101 at 2 fs on the
342-atom water fixture. A separate 50-step full-POPC pair measured a 1.071
pressure/no-trial loop-time ratio with two accepted pressure proposals; this
short, load-dependent result is not production throughput. A separate
six-case investigation with 50 ps warmup
and 400 ps analysis per case is running; its statistical outcome remains
pending. The thermostat and barostat algorithms still differ between engines.
See the [matched water record](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MATCHED_WATER_ENSEMBLE_20261112.md).

**12 Nov independently propagated pressure control:** New eight-step native
POPC and WALP molecular-pressure trajectories completed their constraint
checks, with seven acceptances and one rejection each. Independent OpenMM
reference propagation using the recorded proposal and thermostat-multiplier
schedule passed every position, velocity, cell, constraint and decision
screen. This covers the rejected normal and accepted lateral trials, not all
axis/decision combinations. It does not independently validate thermostat
randomness or constitute long-time NPT acceptance. See the
[trajectory record](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MATCHED_MEMBRANE_PRESSURE_TRAJECTORY_20261112.md).

**12 Nov fresh membrane pressure:** Fresh POPC and WALP states passed all six
force-route pressure components after the previously documented analytic
dispersion-convention adjustment, as well as force, geometry and reference
mesh checks. The unadjusted offsets and original failed pressure comparison
remain recorded. A short conditional semi-isotropic pressure-trial control
passed its numerical, independent decision, mesh and coverage screens on both
systems; its thermostat and dynamics were not independently replayed. Neither
saved-state checks nor that control establish NPT ensemble acceptance. See the
[fresh pressure result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/FRESH_MEMBRANE_PRESSURE_20261112.md).

**12 Nov longer same-state pilot:** One local 1,000-step fixed-cell POPC
trajectory completed after a four-thread capacity check. Preliminary
same-coordinate force and reference-mesh checks pass at steps 0, 100, 500 and
1,000; sampled constraints pass on both engines. The trajectories diverged
past the earlier position and velocity limits, principally in water atoms, so
the separate-trajectory numerical screen remains unresolved. A local
GROMACS-only control also diverged substantially from a tiny velocity
perturbation; this suggests sensitivity but does not rule out engine or
integration differences. The reused acquisition runner enforces a 7,200-second
GROMACS worker timeout rather than the new protocol's stated 3,600 seconds; see
the [in-progress record](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PUBLISHED_POPC_SAME_STATE_PILOT_20261112.md).
This is not pressure-coupled dynamics or membrane acceptance.

**12 Nov published structure and continuation:** A prespecified analysis of
the published POPC trajectory sampled at 1 ns intervals reports mean area per
lipid 0.63111 nm² and phosphorus-plane separation 3.7132 nm, with differences
between the first and last 200 ns. The descriptive block uncertainties do not
establish convergence. A 100-step Gumol–GROMACS fixed-cell continuation
passed native per-step and sampled GROMACS geometry screens; all sampled
positions and velocities passed, but 28 force components on separate
trajectories exceeded their existing screen at step 100. A post-observation
same-state original-topology GROMACS diagnostic passed force and mesh checks;
GROMACS forces on the two trajectory coordinates also differed. The original
failure is preserved and the remaining planned continuations are stopped by
the frozen rule. This remains short-time numerical evidence, not membrane,
ensemble, pressure or Phase 2 acceptance. See the
[structure and continuation result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PUBLISHED_POPC_STRUCTURE_CONTINUATION_20261112.md).

**12 Nov short POPC dynamics:** Three 10-step fixed-cell POPC comparisons
against original-topology GROMACS initially failed because the saved
step-zero velocity phases differed. A post-observation first-frame diagnostic
identified the projected half-kick, and separate aligned follow-ups for all
three frames passed the original sampled position, velocity, force and
constraint screens. The initial unresolved result is retained. These are
related, very short fixed-cell checks, not ensemble or membrane acceptance.
See the [dynamics result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PUBLISHED_POPC_SHORT_DYNAMICS_20261112.md).

**11 Nov reference benchmark:** On the matched saved POPC state and native
constraint targets, a ten-step local OpenMM Reference run passed the existing
initial force-component screen and averaged 5.535 s/integrator step. A
separate 100-step CPU-platform speed investigation averaged 0.919 s/step but
its initial force screen failed on 21 components; it is not a validated
reference path. The published Lipid21 POPC trajectory is now downloaded and
checksum-verified, providing 4,001 frames from 100–500 ns. Three sampled
frames failed the native constraint screen as stored, then passed geometry
screens after separate documented constraint projection. All force components
on the reconstructed states passed the independently evaluated OpenMM
reference and mesh-convergence screens; both implementations use the same
converted topology. A subsequent double-precision GROMACS comparison using
the original source topology also passed all force and mesh screens across
the three states; see the
[original-topology result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PUBLISHED_POPC_GROMACS_FORCE_RESULT_20261111.md).
See also the
[reconstruction result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PUBLISHED_POPC_RECONSTRUCTION_RESULT_20261111.md)
and the
[local benchmark](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/OPENMM_POPC_LOCAL_BENCHMARK_20261111.md).

**11 Nov inventory and continuation:** All six recovery water cases completed
their 220 ps native and reference trajectories, including constraint histories
and independent saved-state checks. The frozen ensemble assessment remains
unresolved at 1 fs because a temperature stationarity screen fails and at
2 fs because a volume stationarity screen fails. Both short membrane heating
runs passed their engineering screens, but do not establish equilibration.
The recovery pressure queue reached its gate and then failed before any pressure
calculation because it attempted to create its existing queue status file a
second time. That failure is retained. The queue transition is now fixed and
a separate CPU reference attempt completed with the existing scientific
settings and limits. All four states pass force, geometry and reference-mesh
checks, but every pressure component fails: the native result is about 171 bar
lower for POPC and 153 bar lower for WALP. A separate diagnostic traced these
offsets to the force-virial and energy-derivative dispersion conventions;
post-hoc residuals are at most 0.019 bar. A prospective check on related
earlier heating frames passed its six component checks, with maximum error
0.01691 bar. The original failed result remains recorded and broader
pressure and ensemble acceptance remain open. See the
[recovery assessment](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/RECOVERY_20261111_ASSESSMENT.md).
The next gates remain longer, adequately sampled ensemble comparisons;
full-membrane pressure validation; structural equilibration of both systems;
and physical benchmarks on a feasible, measured compute allocation.

**10 Nov recovery:** Historical membrane preparation and conditional-reference
artifacts were found locally and checked. The recorded longer water and heating
attempts have partial histories without final manifests; their original water
worker PIDs are absent. A new reference environment and water fixture were
prepared, and bounded independent fixed-state checks passed at 1 and 2 fs.
See the [recovery result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/RECOVERY_20261110_RESULT.md).
The newer developer's raw directories remain unavailable here; neither the
historical partial attempts nor the new short checks close ensemble or membrane
acceptance.

**Cloud capacity preparation:** A private, hash-verified POPC input/source
bundle was synced to private Jobs storage. An initial submission was rejected
for insufficient credits; after the user added credits, a one-hour bounded L4
capacity job was submitted. The [draft](phase-02-cloud-capacity-draft.md)
records its ID, hardware, limits and billing assumptions. The job subsequently
completed its fixed-cell ten-step POPC check; the [result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_POPC_CAPACITY_RESULT.md)
records CPU/GPU agreement and an L4 mean of 1.003 s/step. This capacity check
cannot establish equilibration or authorize the 250 ns run. A subsequent
100-step [RTX follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_RTX_POPC_CAPACITY_RESULT.md)
passed its CPU/GPU screens at a 0.6702 s/step GPU mean; the run length and
compiler differ, and neither measurement establishes production throughput.
The subsequent [1,000-step L4 POPC pilot](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_L4_POPC_PILOT.md)
completed its fixed-cell NVT checks with no reported GPU fallback and all
constraint histories passing. Its loop averaged 1.388 s/step including
diagnostic output; the brief run does not establish equilibration or the
throughput of an NPT production workflow.

**Local reference continuation:** The pinned Python reference packages are
installed locally and a fresh water fixture passed preparation, bounded
independent fixed-state comparisons and semi-isotropic trial checks at 1 and
2 fs, including required GTX 1650 execution for the bounded trial checks. See the
[result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/LOCAL_WATER_REFERENCE_RESULT.md)
for provenance and limitations. This provides a local starting point, not the
missing long-ensemble evidence, momentum qualification or membrane acceptance.

The locally reconstructed full POPC conversion passed a separate fixed-state
force and energy comparison against the original GROMACS source topology;
the reference meshes also converged. Its topology bytes differ from the
missing 9 Nov input, and no accepted local minimized membrane checkpoint was
produced: the bounded optimizer continuation timed out after a stage that
still exceeded the force screens. See
the [local POPC result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/LOCAL_POPC_RECONSTRUCTION_RESULT.md).
The new local WALP23/POPC assembly passed its parameter audit and independent
static force reference; a subsequent checkpoint passed local constrained
minimization screens but still needs independent prepared-state comparisons
and equilibration. See the
[assembly result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/LOCAL_WALP_ASSEMBLY_RESULT.md).

**Momentum observation:** A short native-water diagnostic now records total
momentum and its kinetic contribution. Its original byte-identical logging
control failed; two further uninstrumented processes also differed from the
original control. An isolated constraint-order candidate produced matching
repeat outputs and passed a separate logged/unlogged control on one case; it
has not been adopted or independently qualified. The
[result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MOMENTUM_OBSERVATION_RESULT.md)
retains the failure, bounded measurements and follow-ups. The general cause of
cross-process differences, an independent matched momentum reference and full
ensemble qualification remain open. The earlier continuation artifacts
are on another machine and must be recovered before their outcomes are claimed;
see the [other-machine handoff](phase-02-other-machine-handoff.md).

**Momentum convention follow-up:** An explicit 681-degree native diagnostic
and an independent OpenMM reference were observed on the fresh fixture. A
remover-only reference retained sampled COM motion; a separate per-step
projection follow-up produced near-zero sampled COM motion while native COM
motion remained very small. See the
[result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/LOCAL_MOMENTUM_CONVENTION_RESULT.md).
The native and reference momentum handling and thermostat algorithms still
differ; longer replicated, adequately sampled ensemble comparisons remain open.
All six short three-seed/two-timestep preflight cases subsequently completed
their geometry and independent fixed-state checks; see the
[multi-seed result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/LOCAL_MOMENTUM_MULTISEED_RESULT.md).
The subsequent local six-case investigation completed all numerical checks,
but its temperature intervals and volume effective-sample-size screens leave
both timestep comparisons unresolved. It does not replace the unavailable
longer historical cases.

**Prepared membrane references and pressure moves:** The
[conditional membrane comparison](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-conditional-reference-result.json)
now passes on the freshly minimized WALP23/POPC and pure POPC systems.
Each system has eight independently reconstructed molecular Monte Carlo
trials, covering lateral and normal moves, six acceptances and two rejections.
All force components, energy changes, trial weights, decisions and every-step
constraint checks pass the original limits. WALP uses independently assembled
ff14SB/XML peptide and original POPC ingredients. A tighter reference-mesh
follow-up passes convergence after retaining the initial convergence failures.
These checks validate conditional trial arithmetic; constrained virial,
legacy barostats, long ensembles and physical membrane behavior remain open.

**Previously recorded longer sampling and heating:** The last committed
status recorded six CPU water cases collecting 20 ps warmup plus 200 ps
analysis each under the unchanged statistical screens. Their current status
on the other device is unknown. A faster 64³ reference mesh was rejected after three of 30 extra
frozen states failed component-force tolerances; its partial samples are
excluded. The 96³ replacement passes all 30 frozen states before sampling
and was to reuse the unchanged native trajectories. The same status recorded
bounded 2 ps required-GPU fixed-cell heating/hold runs for both minimized
membranes. Their outcomes are not available here. This short thermal preparation cannot establish
structural equilibration or authorize the five 50 ns physical benchmarks.

Measured contention required an explicit six-hour allowance per native and
reference case. The external supervisors preserve every integration and let
the original controllers record actual process exits, memory and elapsed
time; only the resource allowance changes. See the
[native resource follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ensemble-native-resource-followup-v1.json)
and [reference resource follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ensemble-reference-resource-followup-v4.json).
A [momentum-convention audit](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ensemble-momentum-convention-audit.json)
also reserves full ensemble qualification: the native initializer removes
global translation, while the Langevin reference disables COM removal.
The current fixed statistical comparison is retained unchanged; an explicit
matched momentum/degree-of-freedom convention still needs a prospective check.

The new [full-membrane pressure protocol](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-pressure-protocol-v1.json)
and `scripts/phase2_membrane_pressure.py` cover both minimized and final heated
states of both systems, all three diagonal components, two strain sizes and
two independently constructed reference meshes. Analytic cutoff-membership
corrections define a local force-route derivative; raw estimates are retained.
The comparisons queue behind successful heating and completed native water
runs. They do not validate the thermodynamic pressure of a discontinuous
potential or repair the legacy barostat. Three analytic crossing controls,
including periodic and double-sided crossings, pass.

The [long-benchmark compute requirements](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/long-benchmark-compute-requirements.json)
quantify the allocation gap. Finishing 250 ns in 30 days requires 8.33 ns/day
aggregate, or five simultaneous workers each sustaining 1.67 ns/day; at the
illustrative 1 fs step, that is at most 0.05184 s/step per worker, before
equilibration and output overhead. Local POPC CPU timing extrapolates to
roughly 30 serial years. These are requirements and illustrative arithmetic,
not an allocation approval or a prediction for unmeasured hardware.

**Focused performance continuation:** The Ewald/PME bonded-exception GPU
correction now visits complete ordered candidates, retaining dense fallback
for custom and molecule-wide restrictions. Required GPU regressions and exact
host correction comparisons pass. On the same prepared WALP system, GPU cost
falls from 25.66 to 2.13 s/step (12.02x), with zero fallback; see the
[performance result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/sparse-coulomb-performance-result.json).
The earlier 25.7 s/step figures below are retained baseline measurements.
Current one-thread CPU cost is 3.80 s/step. These ten-step rates still require
major improvement before long physical runs are practical on this host.

The [prepared POPC reference comparison](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/prepared-popc-reference-result.json)
passes all force and energy-change limits against the original GROMACS source
topology with reference mesh convergence. It includes two related states, one
after accepted preparation and ten native steps. The conditional WALP/POPC
follow-up above adds prepared-state force and pressure-move references.
Longer sampling, pressure/cutoff conventions and equilibration/physical
observables remain open. Performance and fixed-state numerical
passes do not close these scientific gates.

**Approved build continuation, 9 Nov:** A versioned
[engineering profile](phase-02-validation-profile-v1.json) and portable
`scripts/phase2.py` preparation/preflight/history tools now exist. Fresh
constrained-water NVE runs and bounded native molecular Monte Carlo/CSVR
trial comparisons pass on CPU and the current GTX 1050 Ti; the
[build summary](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/build-summary.json)
links their evidence and the preserved GPU resource-limit failure. The new
pressure method is explicitly experimental and does not repair the legacy
barostat or reverse the failed uninterrupted water replays. Its next gates
are interacting ensemble statistics, timestep sensitivity, diverse constraint
networks and force fields, independently prepared membrane systems and actual
capacity measurements. The longer physical membrane benchmarks and complete
study-model comparisons below remain required.

**Longer ensemble continuation:** Six 25 ps water cases now complete (three
seeds at each timestep), with all 112,500 completed-step geometry checks and
30 independent force/energy checkpoints passing. The
[prespecified ensemble assessment](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/continuation-summary.json)
remains unresolved at both timesteps: volume samples are strongly correlated,
confidence intervals are too wide, and one temperature stationarity screen
fails. Plan additional sampling from these autocorrelation and timing data;
do not classify a confidence interval containing zero as equivalence. The
new water energy-shift option is explicit and does not change Amber defaults
or establish a membrane cutoff/dispersion convention. A fresh full
[WALP23/POPC assembly audit](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-assembly-result.json)
passes. Constrained minimization and capacity checks use their own frozen
criteria and preserve resource failures before any physical benchmark.

The [minimized WALP23/POPC checkpoint](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-minimization-result.json)
now passes original geometry, contact and tangent-force limits, including a
finer PME force evaluation. Its ten-step CPU/GPU capacity checks also pass
backend consistency and geometry. Initial cost was about 4.0 s/step CPU
and 25.7 s/step GPU with one CPU thread; see the
[capacity result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/walp23-capacity-result.json)
and the accompanying host-load correction. The focused correction fix above
supersedes the initial GPU rate. Profile remaining reciprocal and force
evaluation work before budgeting long runs.
The separate conditional reference above supplies an independent prepared-state
force comparison. Equilibration, NPT sampling and membrane observables remain
open. Longer water sampling also remains necessary; an
[illustrative estimate](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ensemble-next-sampling-estimate.json)
puts six 220 ps native-plus-reference cases near ten hours on this host,
with no assurance that their statistical screens would pass.

The full [pure POPC preparation](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/popc-minimization-result.json)
also now passes the original force/contact/serialized-geometry screens.
Its final force evaluation uses the original unshifted LJ plus dispersion
potential on the saved coordinates. A separate continuous-energy optimizer
was force-checked before use and removed before final screening; earlier
failed/unresolved preparations remain retained. Both minimized membrane
systems now pass the conditional reference comparison above; the later short
heating attempts completed as recorded above, while equilibration and the prespecified physical
observables remain open.
Pure POPC also completed a [ten-step CPU capacity check](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/popc-cpu-capacity-result.json)
from that checkpoint with all 25,856 distances checked each step, averaging
3.81 s/step after preparation workers closed. This CPU-only follow-up adds no
new GPU trajectory claim. Its straight-line 250 ns estimate is about 30 years
at the measured one-thread rate, excluding equilibration, pressure coupling
and trajectory I/O; performance work and a new measured allocation are
required before the planned long runs.

1. **Electrostatics.** The revised direct-Ewald rule passed limited static
   tests but remains a heuristic research candidate. Compare energy, force
   and virial on independently prepared, more diverse and charged systems
   against independently configured, converged references. Establish real
   runtime and memory requirements, safe input limits and error handling.
   The [charged-cell investigation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/CHARGED_EWALD_PME_RESULT.md)
   records a research-only background correction and a failed order-4 PME
   comparison; its initial higher-order checks used unbonded synthetic states.
   A subsequent [Amber import investigation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/PME_AMBER_IMPORT_RESULT.md)
   passed targeted special-pair, related cropped-POPC and required-device
   interface checks; independent membrane preparations and pressure remain open.
   The [actual repository PME comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/PME_CONFIGURED_ROOT_RESULT.md)
   failed at requested accuracy 1e-5 and passed a separate tighter follow-up;
   the explicit order setting is not a validated production configuration.
   Preserve the original regression failures when deciding how tests and
   scientific expectations should change. PME and GPU need separate checks.
   A [device-required POPC investigation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_AMBER_GPU_RESULT.md)
   exposed and corrected missing Amber per-pair Lennard-Jones scales. Its
   same-state follow-up and two related static configurations passed on a GTX
   1650, and strict mode now rejects Coulomb fallback. These tests do not
   select a production GPU configuration.
   A [full Lipid21 POPC source-topology comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_SOURCE_GROMACS_RESULT.md)
   passed CPU energy and force limits against a converged double-precision
   GROMACS reference, after preserving an initial reference-convergence
   failure. The [full-system GPU force comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_FULL_GPU_GROMACS_RESULT.md)
   also passed against that reference and the CPU. This is one static
   configuration, not a membrane ensemble check.
   See the [latest Ewald result](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/EWALD_REVISED_RULE_RESULT.md).
2. **Constrained pressure.** Resolve the legacy barostat mismatch and assess
   the proposed post-scaling projection and impulse/pressure convention with
   independently reconstructed references. Extend successful targeted tests
   to additional constraint networks, force fields and timesteps, then test
   longer interacting trajectories and thermostat integration. Do not infer
   ensemble validity from short diagnostic passes. The [coupled-branch
   comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/HYDROGEN_BRANCH_GMX_PRESSURE_RESULT.md)
   matched GROMACS pressure but found an excessive 2 fs saved-bond error; an
   opt-in guard detects this without resolving the default path. A separate
   [molecular-scaling candidate](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/MOLECULAR_BAROSTAT_RESULT.md)
   preserves geometry and passed limited synthetic OpenMM comparisons and
   thermostat timing. One related cropped POPC state also passed a
   [static molecular-pressure comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_MOLECULAR_PRESSURE_REFERENCE_RESULT.md);
   a [cutoff-corrected follow-up](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_BASELINE_CUTOFF_PRESSURE_RESULT.md)
   passed on three related states after retaining small-strain failures. Its
   broader scientific and production gates remain open. The experimental
   thermostat now rejects degrees of freedom that omit active constraints and
   provides an opt-in [projected-temperature initialization](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/THERMOSTAT_DEGREES_RESULT.md).
   A [full POPC GPU step and original-topology GROMACS pressure comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/FULL_POPC_PRESSURE_RESULT.md)
   passed for one projected state, including a normal-axis finite-strain
   cross-check. It does not validate a trajectory or ensemble.
   [Interacting TIP3P trajectory replays](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine/TIP3P_TRAJECTORY_RESULT.md)
   at 1 and 2 fs failed independent force/pressure limits, although sampled
   same-state comparisons and corresponding GPU/CPU trajectories passed. A
   finer-mesh follow-up also failed uninterrupted replay, but passed 500
   independently reconstructed local steps at each timestep. These results
   do not erase the replay failures or establish an ensemble.
   Separate [fixed-volume TIP3P checks](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine/TIP3P_NVE_RESULT.md)
   passed sampled energy and independent force screens over 5 and 10 ps;
   they do not validate pressure or thermostat coupling.
3. **Membrane behavior.** The cropped POPC smoke capture had severe final
   constraint distortion and is not a membrane result. Once the electrostatic
   and pressure references are controlled, perform the planned POPC and WALP23
   checks against prespecified observables; independently review the physical
   preparation and the limits before declaring a scientific gate passed. A
   [ten-step GPU compatibility check](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_GPU_THERMOSTAT_RESULT.md)
   passed engineering guards but started far from equilibrium and is not a
   membrane validation. An idealized capped [WALP23 peptide scaffold](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_SCAFFOLD_RESULT.md)
   has been built and cleaned. Its [water-only static force comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_WATER_REFERENCE_RESULT.md)
   passes. An [exploratory WALP23/POPC assembly](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_POPC_ASSEMBLY_RESULT.md)
   now passes its parameter audit after repairing a failed export. Its
   [static CPU/GPU comparison](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_POPC_STATIC_RESULT.md)
   passes against independently assembled ingredients. A subsequent bounded
   [restrained preparation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_POPC_PREPARATION_RESULT.md)
   passed coarse checks and produced a checked restart after resource and
   force-screen failures. A later constraint audit found that OpenMM did not
   create the H–H constraint for the waters in this Amber topology; those
   restarts are not accepted as rigid-water preparations. They are not an
   equilibrated membrane or a membrane validation. A corrected [rigid-water
   diagnostic checkpoint](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/WALP23_RIGID_WATER_RESULT.md)
   has since passed serialized geometry checks, while two corrected cleanup
   attempts failed their raw-force screen. One GPU compatibility step also
   completed, with strongly negative instantaneous pressure; no physical
   membrane or ensemble validation follows from that step.
   The same omission affected [all three cropped POPC preparation fixtures](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/cropped-popc-water-audit-20261109.json);
   their initial water geometry was not rigid even though subsequent Gumol
   diagnostics enabled water constraints. The reusable preparation script has
   now been [corrected and checked](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/POPC_PREPARATION_RIGID_WATER_FIX_RESULT.md)
   on a new cropped fixture, which remains an engineering input only.

## Broader work needed for acceptance

- The [membrane compute and equilibration plan](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_COMPUTE_AND_EQUILIBRATION_PLAN_20261112.md)
  translates the short pressure-coupled POPC timing into an illustrative
  allocation gap and records the remaining water, performance,
  equilibration and physical-screen dependencies. Its fixed-state component
  timings are not production throughput measurements. A subsequent
  [moving-state profile and structural diagnostic](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MOVING_PROFILE_AND_STRUCTURE_20261112.md)
  and [staged equilibration implementation specification](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_EQUILIBRATION_STAGES_20261112.md)
  clarify the proposed speed and restart work; neither establishes membrane
  equilibration or Phase 2 acceptance.
- The [matched-water recovery](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MATCHED_WATER_RECOVERY_20261113.md)
  preserves the interrupted attempt and reuses its verified complete 1 fs
  native outputs while restarting the reference runs. All six recovered
  cases completed and the original water engineering criteria passed at both
  timesteps. The initial handoff stopped because CMake was missing from the
  service PATH; the subsequent restart integration checks passed, while
  membrane equilibration and qualification remain open.
- The [repeated paired membrane timing](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/PAIRED_MEMBRANE_BENCHMARK_20261112.md)
  provides a provisional, resource-capped pilot size. The
  [experimental checkpoint candidate](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/NPT_RESTART_CANDIDATE_20261112.md)
  has now been integrated and retested. Its short POPC and WALP split-run
  checks passed; long-run qualification remains open. A
  [revised output-safety candidate and segment audit](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/NPT_SEGMENT_SAFETY_20261112.md)
  passed bounded restart, no-overwrite and small-system continuity checks;
  neither establishes membrane equilibration or long-run sampling. A
  [gated pilot driver](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/NPT_MEMBRANE_PILOT_PREPARATION_20261112.md)
  passed an eight-step POPC workflow smoke and the two 1 ps engineering runs.
  A separate [pilot assessment](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_PILOT_ASSESSMENT_20261113.md)
  checked completed outputs and measured WALP geometry and indicative rates.
  The [1 ps pilot results](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/MEMBRANE_PILOT_RESULT_20261115.md)
  passed their engineering checks; equilibration and physical acceptance
  remain open and the measured local rates do not support production runs.
- The [WALP reference candidates](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/WALP_REFERENCE_CANDIDATES_20261112.md)
  identify a qualitative same-lipid experimental comparison and limitations
  of orientation results in other lipids. Peptide acceptance criteria remain
  to be justified and specified before production analysis. A separate
  [WALP structural diagnostic](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/WALP_STRUCTURE_DIAGNOSTIC_20261113.md)
  records tilt, backbone torsions and tryptophan positions and has been
  exercised on the existing short control; it does not assess equilibration.
- Select and version the intended backend, numerical precision, build features,
  target hardware, independent reference environments and applicable criteria.
- Audit complete force-field import and conversions, including every intended
  bonded/nonbonded term, metal site, constraints, water model, mapping, units,
  exclusions and 1–4 interactions; resolve unexplained warnings. Compare
  representative configurations and relevant actual study systems using
  independently prepared references and prespecified tolerances. An
  [independent XML-to-Amber protein/water check](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VILLIN_XML_AMBER_RESULT.md)
  passes for three related villin states after explicitly preserving masses.
  The full POPC source comparison and exploratory WALP23/POPC assembly add
  representative static coverage, but complete study systems and metal
  parameters remain open.
- Validate the chosen integrator, timestep, thermostats, constraints, numerical
  stability and intended ensembles, including difficult configurations. Add
  durable per-step constraint monitoring where required.
- Validate periodic imaging, cell geometry and neighbor/force behavior for
  every chosen geometry. Validate CPU, each intended GPU path and PME on target
  hardware, recording precision, actual device use and fallback separately.
- Retain reproducible inputs, environment, commands, hashes, results and
  failures; repeat affected comparisons after material code or settings
  changes. Complete independent application validation after the build, as
  specified by the build policy, and keep the production go/no-go separate.

## Coordination with Phase 3

Sequence, assembly, model preparation and metal-parameter development can
continue while Phase 2 is open. Record force-field choices, atom and residue
maps, coordinate/topology provenance and prospective metal-site references so
Phase 2 can test the actual prepared systems when available. A sequence audit
or completed model build does not establish metal chemistry or engine
validation, and a synthetic Phase 2 pass does not accept a Phase 3 model.
Changes to a shared force field, backend or geometry can reopen relevant checks
in both phases.
