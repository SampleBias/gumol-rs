# Phase 1 physical and statistical criteria — proposal v0.3

**Status: proposed for user approval; not yet approved.** Named reviewer
selection is deferred as requested. If the user approves, these choices can
be used to plan and run the specified pre-production engineering checks; their
results still have to pass. Independent domain and statistical review remains
required before the affected scientific gates and production go decision can
be accepted. Approval is not permission to launch the 16 pilot trajectories,
the production screen, paid jobs or unbudgeted benchmark runs.

The [working protocol v0.2](phase-01-working-protocol-v0.2.md) remains the
baseline. This proposal, if approved, supersedes the specific draft criteria
below. [Earlier v0.2 proposals](phase-01-review-packet-v0.2.md) are preserved.
These limits were selected after prior diagnostics and literature were read;
they are project choices for new, locked test cases, not retrospectively
prespecified limits for old results and not proof of scientific accuracy.

If approved, this proposal also supersedes any v0.2 instruction to name a
reviewer before beginning a development-only comparison. Reviewer selection
is deferred to the relevant later phases. The exact inputs and criteria must
still be fixed before each new comparison, and qualified scientific review
remains required before the applicable scientific gates, pilots and production.

## 1. Model and data integrity — proposed hard requirements

- The exact source, construct identity, atom names/order, residue and chain
  mapping, metal/ligand identities, bonds, 1–4 terms, constraints, nonbonded
  exclusions, topology parameters, units, coordinates and expected output
  shape must match the declared approved input for **every** checked entry.
  Missing or unexplained differences are a failure; do not silently omit atoms
  or relax a mismatch. Force-field adequacy still needs separate validation.
- Require independently recorded input/record identities and every scheduled
  output frame; reject a missing, duplicate, reordered or non-finite required
  value. Distinct seeds are labels, not proof of independent random streams.
- An incomplete attempt, failed constraint solver, unrecoverable checkpoint,
  failed write/sync or mismatched source identity cannot be marked complete.
  Keep failed attempts and retry in a new attempt according to the approved
  recovery contract. Hashes do not authenticate a producer or make files
  immune to concurrent mutation.

## 2. Force and energy comparison — proposed engineering screen

Compare Gumol with an independently configured reference using locked
configurations, identical physical settings and atom order. Evaluate multiple
preselected configurations for each relevant molecular/water, pure POPC,
SOD3 metal and CXCR4/membrane case when those inputs exist. They are not yet
available as a frozen prospective dataset; no result is claimed here.

- For **each** Cartesian force component, require
  `|F_gumol − F_reference| ≤ 0.01 + 0.0001 |F_reference|` in kJ/mol/nm.
  Report per-component RMS, largest component error, atom identity and all
  failures; do not drop near-zero or large-force atoms.
- For each physically matched potential-energy term and configuration relative
  to a prespecified common reference configuration, require
  `|ΔE_gumol − ΔE_reference| ≤ 0.01 + 0.00001 |ΔE_reference|` in kJ/mol.
  Report raw term energies too. Differences relative to the same reference
  configuration handle constant energy offsets; unexplained, unmatched or
  non-finite terms fail the comparison.
- Use double-precision GROMACS with the source topology when representable;
  compare with OpenMM as an additional check when its terms are independently
  matched. Check explicit 1–4 pairs, water constraints, cutoff, electrostatics,
  mesh and dispersion separately. Report actual precision and CPU/GPU use.
  Skipped devices, CPU fallback when GPU is required and a second engine using
  the same incomplete conversion do not pass the intended independent check.
- These numerical bounds are **project engineering screens**, not published
  universal tolerances. They may fail because implementations approximate PME
  differently. If they fail, keep the result and investigate; any changed
  settings or limits need a documented new version and new held-out cases.
  [OpenMM's validation documentation](https://docs.openmm.org/latest/userguide/library/07_testing_validation.html)
  illustrates force comparison and precision dependence; it does not endorse
  these values. The earlier POPC checks were not prospectively designed for
  these bounds and cannot be reclassified as passes.

## 3. Trajectory and observable checks — proposed engineering screen

- Use the v0.2 **10 ps** production grid: 100 frames per 1 ns pilot, 2,000 per
  20 ns screen, 400 per 4 ns block, time zero excluded. For each expected
  timestamp, propose an absolute allowed difference of **0.01 ps** from the
  schedule, provided indices, step numbers and order also match. No
  interpolation or silent frame deletion. This is a format/clock check, not
  an accuracy criterion for molecular motion. If the chosen format cannot
  meet it, record the failure and review a versioned alternative.
- With matching decoded coordinates, masses, fitting, selections and periodic
  image conventions, require absolute differences no greater than **0.01 Å**
  for each checked RMSD, radius-of-gyration and per-atom RMSF value on each
  locked representative reference case. Fail on non-finite or missing data and
  record reference precision. Cases with motion smaller than the output
  resolution must also be tested against an appropriate higher-precision
  reference; an all-zero result cannot pass merely because 0.01 Å is permissive.
- For explicitly defined hydrogen-bond triplets and frames away from the
  distance/angle decision boundaries, require the same present/absent state in
  every tested frame; report occupancy as a fraction in `[0, 1]`. Test boundary
  ties separately under the declared convention. Distances and SASA need their
  own locked, chemically appropriate reference cases and tolerances before
  they can be used for a study gate; **their numerical thresholds remain open**.
- Existing single-molecule and assembly reconstruction is limited to the
  documented geometries and diagnostic size. The screen above does not extend
  its supported domain to study-size systems or validate periodic SASA.

## 4. Constraints and runtime monitoring — proposed rules

- At each completed integration step, measure each constrained distance from
  the in-memory coordinates after constraint projection. Propose
  `|d − d_target| / d_target ≤ 1e-4` for every constrained distance, with
  positive declared targets; a solver error or exceeded bound fails the
  affected attempt. Do not infer this per-step bound from 10 ps trajectory
  frames or rounded output. The required per-step instrumentation and its own
  precision check must exist first. This is an engineering criterion, not proof
  of correct pressure or thermodynamics. GROMACS documents SHAKE/LINCS
  relative constraint tolerances, but backend-specific behavior must be
  checked. [GROMACS constraint algorithms](https://manual.gromacs.org/documentation/2024.5/reference-manual/algorithms/constraint-algorithms.html)
- For a pilot or production run after its separately accepted equilibration,
  calculate temperature means over successive non-overlapping 50 ps blocks
  from a **1 ps** temperature log, using the validated degrees-of-freedom
  convention. Two consecutive blocks more than **5 K** from the target trigger
  a pause and investigation. This is an operational alarm, not a thermodynamic
  proof or a claim that instantaneous temperature must stay within 5 K.
- A missing required log, non-finite state, failed constraint projection,
  incompatible seed/topology, corrupted output or unsupported cell is an
  immediate stop. Pressure values fluctuate; no arbitrary instantaneous
  pressure cutoff is proposed. Define and validate any pressure gate separately.
- For SOD3, a deviation exceeding **0.30 Å** from an explicitly reviewed
  initial donor–metal reference distance in **five consecutive 10 ps saved
  frames** triggers an inspection flag. It is not an automatic candidate
  exclusion, metal-chemistry acceptance limit or proof of a broken bond. The
  exact donor atoms and reference distances do not exist yet; if they cannot be
  defined and justified, the SOD3 model gate remains open. Do not discard a
  real thermal response merely because it triggered this flag.

## 5. Independent pure POPC reference — proposed physical screen

For the pure, fully hydrated POPC reference system **at 303.15 K**, a separate
benchmark from both study temperatures, propose five independently seeded
replicas, each with **50 ns analyzed production after separately documented
equilibration**. This is **250 ns plus equilibration and failed attempts**;
it is not part of the 16 ns study pilot or the 1,600 ns screen. Do not launch
it until its actual compute/storage budget and simulation settings are approved
and the applicable constraint/barostat checks are ready. Five runs from one
structure do not quantify all starting-model uncertainty.

At each saved frame calculate projected area per lipid as `2 * |a × b| / N`,
where `a` and `b` are in-plane cell vectors and `N` is the total number of
POPC molecules in a symmetric bilayer. Prespecify hydration, pressure,
surface-tension convention, lipid/water force fields, cadence and the
validated post-equilibration window before running. Require five valid
replicas. Compute each replica's mean area, then the mean and two-sided 95%
Student-t interval across the five independent replica means (4 degrees of
freedom). The **proposed screening band is 60–73 Å²/lipid** (`0.60–0.73 nm²`);
require the estimated mean and both interval bounds to lie inside it and the
interval half-width to be at most **2 Å²/lipid** (`0.02 nm²`). An unmet band or
precision target is a failed/open screen, not justification to discard runs
or change the band after seeing data. If time-series sampling or independence
assumptions are questionable, report the result as unresolved.

The broad band is a **project screening choice**, not an experimental
confidence interval. Two published fully hydrated POPC estimates near 303 K
are approximately 64.3 and 68.3 Å²/lipid; the Lipid21 study reports both, and
the earlier experimental paper reports 68.3 ± 1.5 Å²/lipid at 30 °C.
[Lipid21 reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC9007451/);
[experimental measurement](https://pubmed.ncbi.nlm.nih.gov/16604469/).
Passing area per lipid alone does not validate bilayer thickness, pressure,
compressibility, lipid order, WALP23, CXCR4, or behavior at 310.15/330 K.
Those additional criteria and references remain open.

## 6. Statistical inference and selection — proposal

- Use the v0.2 per-replica mean aligned backbone RMSD and the within-family
  heat-response interaction `(candidate 330 − candidate 310.15) − (reference
  330 − reference 310.15)`. Use the predeclared four-independent-group
  Welch–Satterthwaite approximation, two-sided tests and all **five** planned
  valid replicas per group. Require the full prespecified frame grid and
  model gates. If an arm is incomplete, variance/standard error is degenerate,
  sampling is inadequate or assumptions cannot be supported, report the
  contrast as **not assessable**, retain all attempts and do not rank it.
- For each family, Holm-adjust the two candidate primary p-values at **0.05**;
  the two protein families are separate and this is not global error control
  across families. Report raw estimates, unadjusted and adjusted p-values and
  **pointwise**, unadjusted two-sided 95% intervals. Do not describe those
  intervals as simultaneous family-wise intervals or infer equivalence from a
  non-significant result.
- Propose a planning precision target: every primary contrast used for a lead
  decision must have a pointwise 95% interval half-width **≤ 0.5 Å**. This is
  an arbitrary study planning resolution, not an experimentally established
  clinically or biologically meaningful effect. It must be reassessed if
  experimental knowledge later requires finer precision. This is an outcome
  gate evaluated after the screen, not a condition that can be demonstrated
  before any production data exist.
- A candidate becomes an **eligible computational lead** only if all model,
  trajectory, sampling and precision gates pass; its Holm-adjusted p-value is
  ≤ 0.05; its interaction estimate and pointwise 95% interval are entirely
  below zero; and required safety and chemistry review has no unresolved
  blocker. This indicates a lower increase in the selected RMSD metric under
  heat relative to its reference, not proven folding stability, cell function,
  safety, radiation protection or therapeutic benefit.
- Select at most one eligible candidate per family, using the most negative
  interaction estimate. If the top estimates differ by **≤ 0.04 Å**, call them
  tied and select no lead until a prospective tie-break procedure is reviewed;
  if no candidate meets all gates, select none. N180A/R186A and E343D remain
  a control and comparator, respectively, and are not ranked as leads. The
  0.04 Å choice is a conservative sum of four 0.01 Å per-window numerical
  comparison bounds, conditional on those bounds holding for the four means;
  it is not a biological equivalence margin and does not quantify force-field,
  sampling or model uncertainty.
- As an exploratory sensitivity analysis only, use **10,000** independent
  within-group bootstrap resamples and report a percentile interval; no
  automatic switch of the primary test or post-hoc test selection. Use NumPy's
  `Generator(PCG64(seed))`, one generator per contrast and these fixed seeds:
  SOD3 C195S `1628409888`, SOD3 R213G `476094568`, CXCR4 R334X `1778021640`
  and CXCR4 E343K `1263237101`. Sort each group's values by replicate ID. For
  each iteration call `integers(0, 5, size=5)` once per group, in candidate-hot,
  candidate-baseline, reference-hot, reference-baseline order; calculate the
  contrast from the sampled values. Use the 2.5% and 97.5% percentiles with
  NumPy's `linear` quantile method on float64 values, and record the exact
  NumPy version. The bootstrap and normal/t approximation can both be
  unreliable at n=5. Implement and independently check their quantiles,
  failure handling and software versions before production; expert statistical
  review is deferred, not replaced by user approval of this draft.

## 7. Approval and remaining gates

User approval of this proposal would authorize using these **provisional**
criteria in the next development planning and specified engineering checks,
subject to fixed input versions, safety and resource boundaries. It would not
assert that any threshold has passed, validate the scientific models, appoint
reviewers or authorize a pilot, production run or paid expenditure. Qualified
reviewers can be named later, but the applicable metalloprotein, GPCR/membrane,
simulation and statistics reviews must be documented before their scientific
gates and final production go/no-go can pass.

Before Phase 1 can be considered **planning-complete**, record the user's
approval or amendments, link the accepted version and preserve all prior
versions. SOD3 metal force-field limits, membrane thickness/WALP23, SASA,
distance validation, pressure coupling, sampling adequacy, equilibration,
model mappings, reviewer names and the compute budget remain open tasks in
later phases. They cannot be marked passed merely because this proposal is
approved.
