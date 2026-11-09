# SOD3/CXCR4 study: model and validation decisions

Status: **approved direction; protocol not frozen; production blocked**.
Version 0.1, 2026-11-06. This record translates the user's approved staged
plan into reviewable decisions. It does not assert scientific review, select
numerical acceptance thresholds, or authorize production before the gates in
[FINAL_PUSH_PLAN.md](../dev_archive/docs/FINAL_PUSH_PLAN.md) pass. Record changes and their reason
before examining candidate outcomes.

The later [Phase 1 working protocol](study-readiness/phase-01-working-protocol-v0.2.md)
records provisional choices made under the user's delegated authority,
including lead-extension accounting. Scientific review and protocol freeze
remain open; this earlier decision record is retained for context.
The user's later [build and validation policy](study-readiness/BUILD_VALIDATION_POLICY.md)
defers reviewer selection throughout development and schedules independent
application validation after completion, superseding earlier reviewer-timing
language in this historical record.

## Study question and matrix

Compare prespecified structural responses of SOD3 constructs and CXCR4
constructs separately at 310.15 K and 330 K. Thermal stress is a proxy, not
oxidative chemistry or radiation. Structural measures do not establish SOD3
activity, secretion, CXCR4 signaling, migration, or therapeutic efficacy.
The user identified mesenchymal stromal cells (MSCs) as the intended biological
context; tissue of origin, target tissue and delivery/use case remain to be
specified. These isolated-protein models do not simulate MSCs as cells.

The working panel is canonical SOD3, C195S, R213G and N180A/R186A control;
canonical CXCR4, R334X, E343K and E343D. SOD3 names use mature/PDB numbering:
precursor positions are 18 higher for the recorded sequence. The control is
not ranked as a lead. The proposed initial screen is two temperatures, five
independent seeds and 20 ns per construct-condition-seed: 80 trajectories,
1,600 ns excluding preparation and extensions. Five seeds and 20 ns are
design choices, not proof of convergence. The manuscript requires at least
three replicates per protein-condition pair. Whether the 100 ns lead includes
the screen, the selection rule and treatment of missing runs remain open.
The existing `examples/study_manifest.toml` covers two truncated references
and must not be used as the expanded production matrix. The new
[`study_panel_draft.toml`](../examples/study_panel_draft.toml) expands all
eight constructs and records family and role, but points to deliberately absent
topologies and placeholder selections. It is a planning matrix; parsing it does
not run simulations, validate the models or close the protocol gates.

## SOD3 model decision and review

- Use 2JLP as the experimentally resolved core and prepare a full,
  sequence-checked tetramer as the primary candidate model. The core structure
  and a biochemical assembly study support the tetramer, while the flexible
  termini remain model uncertainty ([structure](https://pubmed.ncbi.nlm.nih.gov/19289127/),
  [assembly](https://pmc.ncbi.nlm.nih.gov/articles/PMC1217485/)).
- Reconcile all chains with canonical P08294, including the recorded T40A
  mature numbering reversion, and audit intended mutations, termini,
  disulfides, missing atoms, chain mapping and sequence after every conversion.
  Specify mature sequence and cleavage state before model freezing.
- A checksum-pinned source audit now checks all four chains independently:
  chains A/B/C/D have 168/166/167/169 observed residues, respectively, and
  each has the same T40 versus canonical A mismatch. Their missing termini
  differ. This is an audit of deposited residues, not a reconstructed tetramer;
  reproduce using `python3 audit_sod3_assembly_sequences.py source/2jlp.pdb
  source/P08294.fasta` from the study directory.
- The [Phase 3 source audit](../research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3/README.md)
  preserves the pinned bytes and flags an unresolved placement question: the
  PDB has four chains but specifies two separate PISA dimers as biological
  assemblies. The four-chain asymmetric unit must not be presumed to establish
  the intended full-length tetramer geometry.
- Assess the N-linked glycan at Asn89 in the mature-numbered model and
  document the biological source and glycoform; omission requires a justified
  model decision ([experimental report](https://pmc.ncbi.nlm.nih.gov/articles/PMC2100054/)).
- Develop Cu(II)/Zn(II) as a candidate primary state and review coordination,
  protonation, charge, spin and explicit water. Treat other states as distinct
  hypotheses, not automatic replacements. Derive and validate SOD3-specific
  parameters, potentially via QM and MCPB.py; never treat the existing reduced
  SOD1 parameters as a validated SOD3 force field. Fixed-state classical MD
  does not simulate the catalytic redox cycle.
- The N180A/R186A control changes the active-site environment: review its
  metal occupancy and local parameterization rather than assuming it has the
  reference site's parameters. See the [metal audit](../research-results/20261030-sod3-cxcr4/gates/20261105/sod3-metal/README.md)
  for the unresolved His113 bridge, water and donor selections.

**Gate:** an appropriately qualified metalloprotein/QM reviewer accepts the
chosen chemical state, QM method and model, parameter derivation and
independent validation; every construct has a complete audited topology.
Reviewer identity and available QM resources are not yet recorded. Recommend
an independent researcher with metalloprotein electronic-structure and
metal-parameterization experience; model-generation software alone does not
substitute for that review.

## CXCR4 model decision and review

- Evaluate 8K3Z, the CXCL12-bound active-state complex, as the primary
  structural reference for a CXCL12-response question; use the antagonist
  bound 3ODU structure only as a separately identified inactive comparison.
  [Active-state study](https://pubmed.ncbi.nlm.nih.gov/39093700/),
  [3ODU record](https://www.rcsb.org/structure/3ODU).
- Decide whether CXCL12 and Gi are included, and justify the intended state.
  Isolating the receptor does not establish preservation of its active state.
  Check the exact complex and experimental modifications before preparation.
- Build common canonical-sequence backgrounds, including missing residues and
  termini, before introducing each tail variant. Use an ensemble of plausible
  modeled flexible regions; record source and confidence and do not present
  modeled tail coordinates as experimentally resolved. R334X terminates before
  residue 334; verify E343K/E343D identities and full residue mappings.
- Decide disulfides, protonation, phosphorylation, glycosylation and membrane
  composition before freezing. Validate membrane preparation and topology;
  describe a POPC-only model as a simplification when used.

**Gate:** a GPCR/membrane reviewer accepts the state, partners, missing-region
models, membrane and checks. Recommend an independent researcher experienced
with GPCR simulation and membrane-protein preparation. No reviewer or final
model is recorded.

## Endpoints and uncertainty

Provisional primary endpoints are SOD3 metal-site geometry and folded tetramer
integrity; for CXCR4, receptor-core and selected functional-region geometry.
Define precise atoms, metrics, time windows, comparison directions, effect
sizes, chemically meaningful limits and uncertainty targets in a separate
prospective protocol before candidate outcomes are inspected. Review SOD3
metal measures for the inactive control separately. Rank within each protein;
do not infer biological function directly from structural proxies.

Use independent trajectories as replicate units. Prespecify equilibration
exclusion, block analysis, handling of failed runs, estimates and uncertainty,
multiple-testing families, scoring and weight sensitivity. Investigate
between-replica and between-starting-model variation. Neither five seeds nor
20 ns guarantees adequate sampling; missing slow transitions and force-field
error are not captured by a narrow statistical interval ([sampling guidance](https://www.nist.gov/publications/best-practices-quantification-uncertainty-and-sampling-quality-molecular-simulations),
[replica study](https://pubmed.ncbi.nlm.nih.gov/30354113/)).

**Gate:** scientific and analysis reviewers accept endpoint definitions,
uncertainty targets, comparison tolerances, pilot criteria and decision rules
before production. No numerical thresholds are frozen in this record.

## Execution, pilots and resources

Create independently reproducible model inputs and environments; validate
force-field import, constrained pressure and membrane preparation or approve
a separately validated external preparation route. Implement and demonstrate
run tracking and checkpoint recovery, including integrator, random state,
clock and output handling. Validate selected analysis metrics against an
independent implementation on representative trajectories.

Predeclare pilot length, acceptance and stop criteria before running pilots.
Benchmark the actual prepared systems and target host, including PME, I/O and
recovery; record ns/day, bytes per simulated ns, memory, hardware, software
and hashes. Budget equilibration, all 80 screen trajectories, any lead
extensions, checkpoints, backups and failed runs. The prior GTX 1650 check
does not establish capacity or current availability. Compute allocation,
storage, backup and review ownership are not yet recorded. The user has not
selected compute or storage; first benchmark this host, then recommend capacity
and any external allocation from measured throughput and output size. The
current host and CUDA compatibility observations are in the gate ledger.

**Gate:** accepted pilot report, resource budget, frozen executable and inputs,
recovery evidence and reviewed protocol, plus all prerequisite engine and
model gates. Production starts only after these gates are documented as passed
or an explicit reviewed alternative is recorded.
