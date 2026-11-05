# SOD3 and CXCR4 candidate study: design and readiness

Status: **planning and preparation; no candidate production simulations or rankings**.
The eight constructs below are a working shortlist, not validated therapeutic
designs. The existing `examples/study_manifest.toml` describes two truncated
reference constructs and cannot run this expanded study.

## Question and candidate panel

Within each protein, compare candidates with a sequence-defined reference at
310.15 K and 330 K. The thermal condition is a perturbation, not a simulation
of oxidative chemistry or radiation. Rank candidates separately for SOD3 and
CXCR4, and retain controls outside the candidate ranking.

| Protein | Construct | Role | Evidence and interpretation |
| --- | --- | --- | --- |
| SOD3 | Canonical reference | Reference | UniProt P08294 sequence; define the mature construct and assembly before preparation. |
| SOD3 | C195S (mature) | Candidate | Secreted, active tetramer in HEK293 experiments; enhanced MSC efficacy is unproven. [Karlsson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3258874/) |
| SOD3 | R213G (mature) | Exploratory candidate | Activity retained in a mouse study but localization changed; reduced matrix binding may help or harm depending on target tissue. [Hartney et al.](https://pubmed.ncbi.nlm.nih.gov/25085920/) |
| SOD3 | N180A/R186A (mature) | Inactive control | Secreted in HEK293 experiments with undetectable activity; do not rank as an antioxidant lead. [Case et al.](https://pubmed.ncbi.nlm.nih.gov/23339859/) |
| CXCR4 | Canonical reference | Reference | UniProt P61073, full-length sequence. |
| CXCR4 | R334X | Exploratory candidate | Enhanced migration was reported in a human MSC experiment; disease-associated loss of regulation is a concern. [MSC study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8647223/); [directed migration study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9173760/). |
| CXCR4 | E343K | Exploratory candidate | A full-length regulatory-tail variant with altered signaling and migration in cell assays; associated with WHIM syndrome. [McDermott et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3390956/). |
| CXCR4 | E343D | Comparator | Conservative substitution at the same position; a HeLa cell study found no functional changes versus wild type in its assays. [Wang et al.](https://link.springer.com/article/10.1186/s12860-021-00347-9). |

MSC-specific function and safety cannot be inferred from non-MSC experiments.
The evidence above is a rationale for study, not a predicted ranking.

## Numbering and source-structure audit

On 2026-11-04, `/home/s4mpl3bi4s/Downloads/SOD3.pdb` matched the SHA-256
recorded for 2JLP (`d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40`).
Its DBREF maps 2JLP mature residues 1–222 to P08294 precursor residues 19–240.
Thus, for this mapping, **precursor position = mature/PDB position + 18**.
The deposited chain A identities were checked directly:

| Literature / PDB mature position | P08294 precursor position | 2JLP chain A |
| --- | --- | --- |
| C195S | C213S | CYS 195 present |
| R213G | R231G | 213 has no coordinates |
| N180A | N198A | ASN 180 present |
| R186A | R204A | ARG 186 present |

The deposited 2JLP sequence also has THR at mature position 40, while DBREF's
SEQADV records ALA at P08294 position 58. This conflict was not included in the
earlier engineered-mutation audit because the PDB labels it `CONFLICT`. A
canonical reference therefore requires an explicit T40A (mature) / T58A
(precursor) reversion and validation; alternatively, comparisons must name
the T40 background. Do not mix backgrounds. PDB annotations identify chain A
disulfides 45–190 and 107–189; check the intended disulfide state for every
prepared construct. Verify the full sequence and atom-to-residue mapping again
after preparation, including all chains and mutation identities.

Reproduce the source-site check with
`python3 research-results/20261030-sod3-cxcr4/audit_candidate_sites.py PATH/TO/2JLP.pdb`.
It checks the recorded file checksum and chain-A identities; it does not check
prepared candidate structures or validate a force field.

For CXCR4, the existing audit identifies the deposited L125W substitution,
missing coordinates 2–26, and the break at 229/230. Use the canonical sequence
as the intended reference and document the W125L reversion. R334X terminates
the sequence before residue 334; E343K and E343D change residue 343. The
existing 3ODU-derived 2–319 construct contains none of these sites. A
tail-inclusive model must retain the full reference sequence through 352 and
document reconstruction and uncertainty. Reconstructed flexible regions are
not experimental coordinates. See [RCSB 3ODU](https://www.rcsb.org/structure/3ODU)
and `structure-audit.json`.

A second structural reference is now available: [8K3Z](https://www.rcsb.org/structure/8K3Z)
is an experimentally resolved CXCL12–CXCR4–Gi **active-state complex**. Its
chain A coordinates cover canonical CXCR4 residues 25–320 and match the pinned
P61073 sequence at every observed residue, including leucine 125. The backbone
is continuous at 229/230 (C–N 1.336 Å); its chain has no observed alternate
atom locations and PDBFixer reports no missing internal heavy atoms. Sulfur
pairs 28/274 and 109/186 are approximately 2.03–2.04 Å apart and require an
explicit disulfide decision during topology preparation. PDBFixer reports
terminal OXT absent at residue 320. See `gates/20261105/cxcr4-active-scaffold.json`.

`prepare_cxcr4_active_scaffold.py` extracts the chain into ignored
`source/derived/cxcr4-8k3z-active-audited-20261105/`, checking source and
sequence hashes, residue identities, every peptide connection and serialized
heavy-atom coordinates. The extraction omits CXCL12 and Gi and is not proof
that an isolated receptor retains the active conformation. It also omits
residues 1–24 and 321–352: **R334X, E343K and E343D are still outside the
model**. The scaffold has no hydrogens, glycans, membrane, terminal chemistry
or force field and is not simulation-ready. It is an additional conformational
reference, not an automatic replacement for the inactive 3ODU comparison.
Resolve the biological state and treat active/inactive starting conformations
as a controlled modeling choice before comparing candidates.

The [AlphaFold DB reference model](https://www.rcsb.org/structure/AF_AFP61073F1)
includes all 352 residues and is a possible source of a *predicted* tail for
further assessment. On 2026-11-05 the AlphaFold API identified model version 6,
but attempts to retrieve its coordinates and predicted-aligned-error file
returned HTTP 403. No local tail confidence analysis or hybrid model was
performed. Global model confidence cannot substitute for residue-specific
confidence, and a single predicted flexible-tail conformation would not by
itself validate a variant comparison.

## Efficient execution order

1. **Define model scope.** Record source sequences, isoforms, residue numbering,
   termini, assemblies, protonation, disulfides, glycosylation, metal oxidation
   states and solvent for each protein. Build a common background per protein.
   Assess whether the truncated 2JLP assembly adequately represents the
   biological SOD3 assembly before using it to compare candidates. Retain
   alternative plausible models where uncertainty could alter conclusions.
2. **Close the existing engine gates.** Recreate the POPC conversion and
   compare Gumol and OpenMM using matched settings and predetermined tolerances.
   Resolve 1–4, water, electrostatics, dispersion, and constraint semantics.
   Run the POPC and WALP23 reference checks. Existing fixture and one-step
   results in `README.md` are historical and do not validate the candidates.
   The warning audit below narrows one cause but does not close this gate.
3. **Prepare models and validate identities.** Build reference and candidate
   topologies with the same force-field choices within each comparison. Validate
   the SOD3 metal-site model, including charges, geometry and disulfides. Resolve
   CXCR4 missing segments, mutation reversion and membrane embedding. Verify
   sequence, bonds, atom names, charge, metal coordination, no clashes, and the
   exact variant after every conversion. Save inputs, checksums and provenance.
4. **Pilot before committing to production.** Minimize and equilibrate, then
   run short independent pilots to evaluate stability, constraints, reference
   geometry, membrane properties, output and throughput. Set numerical
   acceptance criteria before inspecting candidate results; duration and
   tolerances are still to be specified based on reference data and hardware.
5. **Screen and extend.** The existing matrix lists five velocity seeds,
   20 ns per screen, NVT/CSVR, 2 fs, hydrogen-bond constraints and 0.15 M
   monovalent salt in the topology. Eight constructs × two temperatures ×
   five seeds = 80 trajectories and 1,600 ns for the complete screen. The 100 ns
   lead duration is recorded, but whether it includes the 20 ns screen and
   the selection rule are unresolved. Record those decisions before production.
6. **Analyze and rank separately within each protein.** Prespecify primary
   endpoints, functional regions, direction, thresholds, weights and missing
   data rules before unblinding results. Use independent trajectories as the
   replicate unit; exclude equilibration, report effect sizes and uncertainty,
   and use time blocks without treating frames as independent replicates.
   Proposed readouts: SOD3 coordination geometry, fold, disulfide/assembly
   behavior and solvent exposure; CXCR4 transmembrane geometry, loop and tail
   dynamics. MD does not measure SOD activity, receptor signaling or homing.
   Require relevant activity/secretion or receptor expression, signaling and
   directed migration assays before promoting a candidate as a biological lead.

The existing output template `examples/analysis_selections.toml` contains a
placeholder pair and residue indices in topology order. It is not ready for
these constructs. Tail variants, protonation and phosphorylation choices need
explicit treatment; comparing global stability alone cannot predict trafficking
or phosphorylation-dependent signaling.

The metal-site record cites parameters optimized for reduced **SOD1**, not
SOD3. The [original publication](https://pubs.acs.org/doi/abs/10.1021/jp5078906)
therefore does not itself validate their transfer to the SOD3 site. In
addition to the recorded missing RESP charges and improper torsions, the
transfer, oxidation state and geometry must be justified before the model is
used for simulation.

On 2026-11-04, the two `/tmp/gumol-reference-popc*` input paths in the saved
diagnostic were absent. The default `python3` could not locate OpenMM, ParmEd
or PDBFixer, and `nvidia-smi` could not communicate with a driver in the
current execution environment. These observations do not establish the state
of other Python environments or GPU access outside this environment. Restore
the inputs and an appropriate environment, and check the actual execution
host before repeating the membrane gate.

Later on 2026-11-04, the source inputs and an isolated comparison environment
were restored, reference sequences were audited, and incomplete scaffolds were
prepared. A convergence study reduced the Gumol/OpenMM force discrepancy using
direct Ewald; PME convergence and the membrane production gate remain open.
See `gates/20261104/README.md` for methods, results and limitations.

A subsequent audit found that the earlier comparison omitted 45,568 explicit
`[ pairs_nb ]` terms in both readers. A corrected diagnostic conversion now
restores them; the initial trajectories and earlier source-conversion agreement
must not be used to validate the intended force field. See
`gates/20261104/multiconfig/README.md` for the correction and outstanding gates.
Native double-precision GROMACS reruns have since been compared on the original
configuration and two correlated short-run frames after accounting for rigid
water harmonic terms. These are static diagnostics; membrane equilibration,
prospective tolerances, and production validation remain outstanding.

On 2026-11-05, three separately seeded 2 ps POPC diagnostics and a small
Gumol mesh scan were performed. The starts were shared and unequilibrated;
the results do not close the membrane gate. Full-precision periodic coordinate
preparation and the numerical findings are recorded in
`gates/20261105/README.md`.

The follow-up dispersion audit identified a substantial pressure correction
and reproduced a missing constraint-virial contribution on a rotating dimer.
An optional Amber dispersion correction is now available, but it does not fix
the constraint issue. Keep pressure-coupled production blocked until pressure
and stress under constraints are independently validated. See
`gates/20261105/dispersion/README.md`.

The subsequent pressure follow-up corrects angular contributions to the atomic
stress tensor and validates them on small reference systems. A separate
coupled-constraint virial prototype remains outside the integrator; the NPT
gate is still open. See `gates/20261105/dispersion/PRESSURE_PROGRESS.md`.

The SOD3 follow-up audited both copper alternates across all four crystal
chains and prepared two uncapped site-coordinate templates. The two chain-A
alternates differ substantially in Cu–His113 distance. Neither template is a
parameterized metal model, and crystal geometry does not establish redox or
protonation state. See `gates/20261105/sod3-metal/README.md`.

## POPC warning investigation

The saved smoke log includes many missing bond, angle and dihedral warnings.
Code inspection shows `System::check_potentials` checks type-based interaction
tables, while the Amber importer installs bonded interactions by atom index
(`gumol-input/src/amber.rs`, `add_bonded_potentials`). Consequently, those
bonded warnings can occur despite indexed potentials being present. This is a
plausible diagnostic mismatch, not proof that every interaction is correct.
The water hydrogen Lennard-Jones pair warnings also require interpretation in
the selected water model. Inspect the actual imported topology and compare
component energies and forces before declaring the warnings harmless.

## Remaining decisions

Select tissue and use case, agree the primary outcome and candidate thresholds,
choose whether to model or experimentally address missing and flexible regions,
and define acceptable model uncertainty, compute budget and wet-lab follow-up.
The panel and study protocol need scientific review before results are used for
therapeutic decisions. No output in this record demonstrates efficacy.
