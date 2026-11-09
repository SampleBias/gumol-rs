# Phase 2 remaining work and dependencies

**Working inventory, 9 Nov 2026.** Phase 2 remains in progress; the
[phase plan](phase-02-engine-and-reference-validation.md) is authoritative
for its tasks and acceptance gates. The checked items there describe
development investigations, not completion of the broader gates. Phase 3
development is proceeding concurrently; acceptance still depends on the
applicable Phase 2 checks. No reviewer selection is needed during the build
under the [build policy](BUILD_VALIDATION_POLICY.md).

## Immediate engine work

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
