# Phase 1 independent review packet — v0.2

**Status: prepared for review; no reviewers assigned and no sign-off received.**
The [working protocol](phase-01-working-protocol-v0.2.md) and
[criteria register](phase-01-criteria-register-v0.2.md) remain drafts. This
packet makes the unresolved decisions and candidate checks reviewable. It does
not authorize a pilot or convert an engineering screen into scientific
validation. Do not send this packet to anyone without an authorized workflow.

## Proposed independent engine comparison

**Purpose:** test whether the selected implementations evaluate the *same*
parameterized model consistently. Agreement is necessary for that implementation
check but cannot show that the model is biologically correct or adequately
sampled. Before running a new comparison, a simulation reviewer must accept
and version the exact datasets, engine versions, settings and limits below.

1. Use Gumol with the selected CPU configuration as the implementation under
   test. Prepare an independent source-system calculation with double-precision
   GROMACS; use OpenMM as an additional check where it can represent the same
   terms. Version binaries, build features and precision. For the POPC source,
   independently account for explicit 1–4 pairs and constraint semantics:
   the [existing audit](../../research-results/20261030-sod3-cxcr4/gates/20261104/multiconfig/README.md)
   documented a shared-conversion omission. A second engine reading the same
   incorrect conversion is not an independent source-force-field reference.
2. Define and hash before evaluation the exact topology, atom mapping,
   coordinates, box, exclusions, cutoff, electrostatic tolerances/mesh,
   dispersion corrections, constraints and units. Use an independently
   prepared molecular/water control, POPC/water system, and the reviewed SOD3
   metal model and CXCR4/membrane inputs when available. Include more than one
   preselected configuration per applicable system. Exact configurations and
   numbers are **open**, not retrospectively selected from candidate results.
3. At each identical configuration, report potential-energy components and
   every per-atom Cartesian force in kJ/mol and kJ/mol/nm respectively. Require
   matching shapes, labels and finite values. Compare matched energy terms and
   energy *differences relative to the same reference configuration* so a
   constant energy offset cannot disguise a force error. Identify terms that
   cannot be matched or decomposed; an unexplained term is an open gate.
4. **Proposed development-screen limits for reviewer decision, not approved
   scientific limits:** for each Cartesian force component `j`, require
   `|F_gumol,j − F_ref,j| ≤ 0.01 + 1e-4 |F_ref,j|` kJ/mol/nm. For each
   matched energy-change term, propose `|ΔE_gumol − ΔE_ref| ≤ 0.01 +
   1e-5 |ΔE_ref|` kJ/mol. Also report force-component RMS and maximum errors,
   energy decomposition and every failure, with no silent outlier removal.
   These are pragmatic screening proposals with absolute floors near zero and
   relative scaling; they were drafted **after historical diagnostics were
   reviewed**, so must not be represented as unbiased thresholds for those
   results. They do not derive a biological error budget from the OpenMM
   documentation or establish accuracy on a new force field. Reviewer must
   justify or revise them *before* the new held-out cases are evaluated.
5. Run matching CPU and each intended GPU/PME configuration separately; record
   actual device use and any fallback. Missing reference support, non-finite
   output, mismatched physics, silent fallback or an exceeded frozen screen is
   a failure/open finding, not a pass. Keep original results even if a new
   independently approved criterion or test version is later defined.

OpenMM's [testing documentation](https://docs.openmm.org/latest/userguide/library/07_testing_validation.html)
illustrates independent per-atom force comparisons and precision dependence;
it does not validate the proposed limits or these study systems. Separate
prospective checks are required for integration drift, pressure and constraint
virial/timing, ensemble behavior, membrane observables and restart. Select
meaningful physical limits and reference measurements before those tests; the
legacy one-step and synthetic checks do not provide such limits.

## Proposed trajectory and observable checks

- Confirm the v0.2 scheduled grid before production: 10 ps between frames,
  100 frames in a 1 ns pilot, 2,000 in a 20 ns screen and 400 in each 4 ns
  block. Verify units and every index; define format-specific timestamp
  tolerance before evaluating files. Equilibration is separate.
- For equivalent *decoded coordinates* and explicitly matched imaging,
  selection, masses, fitting and reference conventions, propose a reviewer
  decision on a **0.01 Å absolute engineering screen** per RMSD, Rg and
  per-atom RMSF value, only for a locked representative fixture and recorded
  coordinate precision. This is not a biochemical threshold and is not
  established for study trajectories. Non-finite reference values, different
  images or unsupported cases are failures/investigations, not successes.
- Specify separate reviewable criteria and independent reference methods for
  metal geometry, molecular/assembly integrity, hydrogen-bond occupancy,
  distances, periodic SASA, time/segment continuity and sampling. No numerical
  physical or biological thresholds have been accepted for these quantities.
- The existing fixed orthorhombic and 128-atom diagnostic cases cannot establish
  triclinic, study-size or physical assembly correctness. Require separate
  validation for the actual cells, mappings and system sizes before production.

## Decisions required from independent reviewers

| Role | Decision requested | Current state |
| --- | --- | --- |
| Simulation/force-field | Freeze representative systems, independent conversion/reference route, error metrics and justifiable tolerances; review timestep, constraints, Ewald/PME and backend precision. | Unassigned; criteria not approved. |
| Metalloprotein/QM | Accept SOD3 Cu/Zn state, histidine bridge, ligand and water identities, protonation, charges, derivation and model-specific validation; include the control. | Unassigned; chemistry and reference criteria open. |
| GPCR/membrane | Review 8K3Z-based CXCL12/Gi scope, humanization, missing flexible regions, membrane composition and pressure/ensemble validation. | Unassigned; state and membrane gates open. |
| Statistics/sampling | Review the four-group Welch contrast and assumptions, two family-wise Holm corrections, estimand, five-replica rule, correlation, missing runs, windows, precision targets, stopping and ranking. | Unassigned; inference and sampling criteria not approved. |
| Study lead / operations | Review the adipose-MSC context, 330 K heat proxy, target claims, pilot scope, resource estimate, provenance, actual host/storage and go/no-go process. | Unassigned; no pilot budget or operational approval. |

For each review, retain the reviewer's identity and expertise, independence and
conflicts, reviewed artifact hashes, scope, dated decision (accept/revise/no-go),
conditions, evidence links and required follow-up. Do not fill these fields on
another person's behalf. Reviewer acceptance of a method does not itself show
that later experiments or checks passed. Assign owners for all outstanding
items, version approved changes and reopen dependent gates as needed.
