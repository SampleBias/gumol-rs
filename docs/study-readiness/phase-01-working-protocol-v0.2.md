# Phase 1 working protocol and decision record — v0.2

**Status: working draft, not a frozen scientific protocol. Production: no-go.**
The user approved the readiness plan and delegated ordinary project decisions
on 07 Nov 2026. This record makes provisional decisions on that authority;
external scientific and technical review has not occurred. This v0.2
clarifies trajectory sampling and attaches proposed validation and review
materials; [v0.1](phase-01-working-protocol-v0.1.md) remains available. Changes
require the procedure below. Do not run pilots or production merely because this draft or
its matrix exists.

## Scope and source

The immediate question is whether selected SOD3 and CXCR4 constructs show
structural changes under a defined thermal perturbation relative to their own
reference constructs. Analyze and compare each protein family separately.
The eventual experimental context is **human adipose-derived MSCs in vitro**:
this is a working choice motivated by the published CXCR4 R334X MSC study,
not a claim that the simulations model cells, expression or a therapy. No
particular target organ, donor population, dosing, clinical indication or
in-vivo delivery method is specified or implied. Those would need a separate
experimental protocol and review. The R334X result involved adipose-derived
MSCs and does not establish safety or efficacy; R334X is WHIM-associated.
[Primary study](https://pubmed.ncbi.nlm.nih.gov/34807749/).

The source manuscript is `Scimed_Gumol.pdf`, 13 pages, SHA-256
`81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`.
Its methods call for baseline and stress-proxy comparisons, at least three
independent production replicates, trajectory analyses and a prespecified
statistical plan. Its figures and expected results are not completed results.
The choices below refine the manuscript and existing
[study decision record](../STUDY_DECISION_RECORD.md); where more specific,
they are project choices subject to review, not claims that the paper specified
them.

## Working panel and biological boundaries

Retain the approved working panel and the roles in the
[draft matrix](study-matrix-v0.1.csv):

| Family | Reference | Candidates | Non-ranked control or comparator |
| --- | --- | --- | --- |
| SOD3 | canonical | C195S, R213G | N180A/R186A control |
| CXCR4 | canonical | R334X, E343K | E343D comparator |

The SOD3 names use the repository's mature/PDB numbering; independently audit
mapping to the precursor sequence and each prepared topology. Use a common
background within each family. A complete, audited SOD3 tetramer based on
[2JLP](https://www.rcsb.org/structure/2JLP) is the intended starting direction;
the deposited core and modeled termini are not a completed production model.
The R213G variant is exploratory: altered extracellular-matrix binding is not
universally favorable. [Primary binding study](https://pubmed.ncbi.nlm.nih.gov/15362977/).

For CXCR4, use the active-state [8K3Z](https://www.wwpdb.org/pdb?id=pdb_00008k3z)
complex as the initial structural reference. The working model retains CXCL12
and the Gi heterotrimer to preserve the selected biological context; reconcile
engineered components, missing regions and species with human sequences during
preparation. The alternative 3ODU inactive structure is a separate state, not
an interchangeable starting structure. Receptor-only or alternative partner
models require a documented protocol amendment and reviewer acceptance before
comparison. The complex, termini, variants and membrane are not yet prepared
or scientifically validated.

SOD3 metal occupancy, protonation, donor atoms, glycoform and force-field
parameters, including the control, remain decisions for an independent
metalloprotein/QM review. CXCR4 chemical modifications, membrane composition,
missing-region ensembles and partner models require GPCR/membrane review.
No SOD1 parameter transfer is treated as a validated SOD3 force field.

## Conditions, replicas and duration

Working baseline: **310.15 K (37 °C)**. Working thermal perturbation:
**330.00 K (56.85 °C)**. The latter is a substantial heat perturbation, not a
physiologic fever or a simulation of oxidative chemistry, ionizing radiation
or MSC injury. Results will be described as heat-response structural proxies.
The current draft proposes explicit solvent, 0.15 mol/L nominal monovalent
salt, NVT production with CSVR, 2 fs and hydrogen-bond constraints; these are
not validated defaults. The actual equilibration ensemble, membrane route,
force field, timestep, constraints and any ions or protonation changes remain
subject to Phase 2 and model-specific review. Record actual ion counts and
resulting concentration. No study-scale calculation is authorized yet.

For planning, retain five separately seeded production replicas per
construct-temperature, 20 ns of production each, after separately recorded
equilibration. That is 80 screen trajectories and 1,600 ns of production;
preparation, pilots, failed attempts and extensions are extra. Five replicas
and 20 ns are not a guarantee of precision, adequate sampling or convergence.
If prospective criteria are unmet, the study is no-go or the protocol and
resource estimate must be amended *before* comparative production outcomes
are used. [Replica study](https://pubmed.ncbi.nlm.nih.gov/30354113/);
[sampling and uncertainty guidance](https://www.nist.gov/publications/best-practices-quantification-uncertainty-and-sampling-quality-molecular-simulations).

For planning, permit **at most one candidate lead per family** after the
screen, only if it satisfies prespecified criteria; selecting no lead is valid.
A lead's 100 ns total per replica **includes** its 20 ns screen, so the planned
continuation is 80 ns per eligible replica and temperature, using validated
checkpoint continuity. Extending two leads at both temperatures and five
replicas would add 1,600 ns; the full screen plus those extensions would be
3,200 ns, excluding preparation, pilots and failures. If continuation is not
validated, do not relabel a new run as a continuation; approve a revised design.
Comparative screen inference uses matched first-20-ns production windows;
longer lead-only runs are descriptive unless matched reference sampling and a
revised analysis are approved prospectively. Lead scoring and thresholds are
not yet agreed, so no candidate may be selected now.

## Planned matrix and deterministic seeds

[study-matrix-v0.1.csv](study-matrix-v0.1.csv) is a **planning artifact** with
16 pilot rows and 80 screen rows; it is not a runnable input or evidence of
executed work. Every row has a distinct velocity seed and thermostat seed;
all 192 planned stream seeds are distinct. Distinct seeds provide distinct
initialization values, not proof of statistical independence or suitable PRNG
stream separation. Confirm the chosen backend actually uses each seed and
supports its range; derive backend-specific random streams only under a
reviewed, recorded protocol. Never silently truncate or reuse a seed.

Generate each integer as `1 + (int(SHA256(key), big-endian) mod 2147483646)`.
The ASCII key is
`gumol-sod3-cxcr4-v0.1|stage|protein|construct|temperature_K|replicate|stream|counter`,
with literal `|` separators, exactly the CSV spelling, stream `velocity` or
`thermostat`, and a decimal counter starting at zero. Allocate in CSV row
order, velocity before thermostat. If a value was already allocated, increase
that stream's counter until it is unique and record the counter. This recipe is
for reproducible labels, not cryptographic authentication.

## Pilot decision and stop rules

The proposed initial pilot includes each family reference plus SOD3 C195S or
CXCR4 E343D comparator, at both temperatures and two seeds: **16 trajectories**.
Plan **1 ns production per pilot after separately recorded equilibration**,
for 16 ns total, solely as an initial engineering and model-feasibility check.
This duration does not establish convergence, prove stability or determine
production adequacy. Before any pilot, scientific reviewers must accept its
scope and durations, define equilibration, physical limits and observation
methods, and the user must approve its measured resource estimate. Revisions
must precede the affected run; unexpected failures are retained, not removed.
Pilot output is not a candidate-ranking dataset.

Immediate operational stop: non-finite state or observable, constraint solver
failure, incompatible topology or seed, corrupted or missing required output,
violated supported-cell policy, unrecoverable checkpoint/segment inconsistency,
or unresolved I/O error. Mark the attempt failed and preserve its record.
Scientifically meaningful bounds for metal geometry, membrane properties,
temperature/pressure behavior, structural integrity, fit quality and sampling
are **not yet set**; they require independent review and must be frozen before
the pilot. Do not substitute an arbitrary software tolerance for these limits.

## Endpoint and inference decisions

The provisional common primary structural endpoint is per-replica **mean
aligned backbone RMSD** over the full 20 ns production window, for the
predeclared common structured region of each family. Align SOD3 tetramer core
and CXCR4 transmembrane core separately to the corresponding first production
frame; select matched atom identities from audited models before production.
The exact atom lists, fit weighting, reference construction, multicomponent
imaging and suitability require Phase 6 review and independent validation.
Regions absent from a variant must not be silently imputed. RMSD is a
structural proxy, not a direct measure of function or a proven prediction of
heat tolerance. SOD3 metal coordination and tetramer geometry, CXCR4 core and
ligand/partner geometry, RMSF, Rg, hydrogen-bond occupancy, SASA and selected
distances remain prespecified **secondary** domains, conditional on valid
mappings, supported periodic analysis and reviewed choices.

For each ranked candidate and family, the primary contrast is the interaction
`(candidate 330 − candidate 310.15) − (reference 330 − reference 310.15)`
on the per-replica mean RMSD. Treat replicas at different temperatures as
unpaired unless a different validated design is prospectively approved; do
not use frames as independent replicas. SOD3 control and CXCR4 comparator are
reported separately, not ranked. Report all replica summaries, effect sizes
and 95% confidence intervals where justifiable; investigate sampling and model
uncertainty separately.

The provisional primary method is a four-independent-group Welch contrast. For
group sample means `m_i`, sample variances `s_i²` and sizes `n_i`, use the
contrast above, variance `V = sum(s_i² / n_i)`, and Welch–Satterthwaite degrees
of freedom `V² / sum((s_i² / n_i)² / (n_i − 1))`. Form the two-sided t test
and confidence interval from that estimate and standard error. Apply Holm
adjustment to the two candidate contrasts **within each protein family** at a
0.05 family level; no claim of across-family error control follows. This
assumes independent replicas across the four groups; sharing an initial model
can leave model uncertainty not captured by that variance. Report unadjusted
and adjusted p-values, raw estimates and intervals without interpreting a
non-significant result as equivalence.

For this draft, confirmatory inference requires all five planned, distinct
replicas in every group and valid, regularly sampled output. Retain and report
failed attempts. A retry may produce the planned replica only under the
versioned recovery rules; no silent replacement or exclusion is allowed. If a
planned replica is permanently missing, a variance is degenerate, sampling is
inadequate or a model fails a gate, report the contrast as **not assessable**
for confirmation; do not rank by that result. Shapiro–Wilk and Levene checks
do not establish assumptions at n=5 and must not automatically choose a test.
A statistician must review the method, assumptions and any fallback before
production; acceptable precision, residue definitions and composite-score
thresholds remain open.

For planning, save an analysis frame every **10 ps** from production time
0.01 ns through the end of the segment; do not include an initial time-zero
frame in the mean. A complete 20 ns screen has 2,000 scheduled frames and a
1 ns pilot has 100. At the proposed 2 fs step, this is one frame every 5,000
steps. Frame times must match the declared schedule within a format-specific
tolerance selected before use; a different timestep or cadence requires a
versioned amendment. The first recorded production frame is the fit reference.

Use the full window `(0, 20]` ns and terminal window `(16, 20]` ns; the
five non-overlapping blocks are `(0, 4]`, `(4, 8]`, `(8, 12]`, `(12, 16]`
and `(16, 20]` ns. With the proposed grid each block has 400 frames and the
terminal window has 400. Assign a frame to its scheduled index, not by a
rounded display time. Compute arithmetic means only after checking the entire
expected sequence, timestamps, units and finite values. Do not interpolate,
quietly drop frames or treat a missing first frame as time zero. Equilibration
criteria and timestamp-format tolerance remain open for Phase 6 review. These
counts and windows do not show that the blocks are independent or that sampling
is adequate. Do not use pilot data or failed or missing runs to revise a
threshold after comparative results are inspected.

## Responsibilities, evidence and change control

The user is the project decision-maker and delegated drafting and routine
technical choices to Codex. This is not an independent human review. Named
human technical, metalloprotein/QM, GPCR/membrane and statistics reviewers,
model owners, compute allocation and storage/backup ownership are **unassigned**;
the relevant gates cannot pass until they are assigned and sign off. Do not
invent a reviewer, claim a review occurred, or commit resources on their behalf.

Record versioned code, executable/build settings, inputs and force field,
model provenance, seed use, selections, hardware, software, output and review
decisions. Keep source and completed artifacts in an agreed durable store with
access controls and backups, plus an independently retained digest record;
verify restore. A SHA-256 alone is a consistency check, not authentication or
proof of execution. `/tmp` and ignored local inputs alone are not the archive.
Durable storage and concurrent-writer control are not yet established.

A change to question, panel, model, reference state, force field, ensemble,
seeds, hardware/backend, analysis, thresholds or duration requires a new
version with rationale, author, date and impact. Reopen affected engine,
model, execution, analysis, pilot and resource gates; retain the previous
version and results. Never replace a failed test with an unrecorded rerun or
revise acceptance criteria to turn an observed failure into a pass. User
approval of the plan does not authorize a substitute engine, paid resources or
production; follow the applicable review and approval gates.

The [criteria register](phase-01-criteria-register-v0.2.md) separates concrete
software checks from scientific values still awaiting review. The
[review packet](phase-01-review-packet-v0.2.md) contains the proposed
independent comparisons and decisions requiring review. The
[change-control procedure](phase-01-change-control-v0.2.md) maps changes to
the gates that must be reopened. The
[phase tracker](phase-01-protocol-and-decisions.md) records remaining work.
