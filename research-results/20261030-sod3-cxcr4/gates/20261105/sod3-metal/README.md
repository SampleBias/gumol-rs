# SOD3 copper–zinc model preparation

This 5 November record preserves the starting geometries and metal-state hypotheses. The [Phase 3 calculations](../../20261108/phase-03-sod3/METAL_CLUSTER.md) extend this work with electronic geometry optimizations, curvature and control-environment checks. Metal force-field fitting and production topology remain open.

## Structural evidence

The checksum-verified [2JLP structure](https://www.rcsb.org/structure/2JLP)
contains four SOD3 chains. Every chain has two deposited copper positions; each
chain's ligand coordinates and both metal positions were checked with
`audit_sod3_metal_conformers.py`. The full measurements and occupancies are in
`conformer-geometry.json`. Residue numbers below are **mature/PDB numbers**;
the canonical UniProt precursor positions are 18 higher.

| Chain | Cu alternate | Occupancy | Cu–Zn, Å | Cu–His113 NE2, Å |
| --- | --- | ---: | ---: | ---: |
| A | A | 0.70 | 6.654 | 3.152 |
| A | B | 0.30 | 6.104 | 2.250 |
| B | A | 0.60 | 6.964 | 3.527 |
| B | B | 0.40 | 6.810 | 3.104 |
| C | A | 0.55 | 7.019 | 3.572 |
| C | B | 0.45 | 6.847 | 3.111 |
| D | A | 0.60 | 6.675 | 3.309 |
| D | B | 0.40 | 6.333 | 2.535 |

In chain A, His113 ND1 is approximately 2.006 Å from zinc, while its NE2 is
2.250 Å from copper alternate B and 3.152 Å from alternate A. The nearest
deposited water oxygen to chain A Cu-B is approximately 2.392 Å; whether it is
a coordinating water, and whether its occupancy is correlated with the metal
alternates, are unresolved. Other chains show distinct distances. Geometry and
occupancy alone do **not** establish the oxidation state, protonation, bond
orders, or simultaneous solvent occupancy.

The [SOD3 QM/MM study by Lintuluoto et al.](https://doi.org/10.1021/acs.jpcb.7b03589)
describes a His113 bridge in the Cu(II)/Zn(II) resting state and a protonation
change associated with reduction to Cu(I). That motivates considering at
least an oxidized bridged state and a reduced, protonated, unbridged state as
separate hypotheses. It does not prove that either crystallographic alternate
is exclusively one of those states. A fixed bonded classical force field
would model one chosen state and cannot by itself simulate the catalytic
redox/proton-transfer cycle.

`candidate-states.toml` records a proposed oxidized bridged primary model and
reduced unbridged sensitivity model, including their tentative donor graphs
and unresolved charge, spin and water decisions. These are pre-parameterization
hypotheses, not validated assignments.

`CLUSTER_DESIGN.md` expands the proposed donor-compatible histidine tautomers,
conditional formal-charge bookkeeping, and the checks required before building
and parameterizing complete capped QM clusters.

## Capped starting clusters

`build_sod3_capped_clusters.py` constructs four tentative capped and
hydrogenated geometries in ignored
`source/derived/sod3-capped-clusters-audited-20261105/`: oxidized and reduced
hypotheses, each with and without the deposited water oxygen A2128. The
four protein segments cover mature residues 96–98, 113, 121–127, and 163.
Keeping adjacent ligands in the same segment avoids overlapping caps and adds
neutral intervening residues to this proposed model. ACE and NME cap heavy
atoms reuse the immediately neighboring crystal backbone coordinates, with
the mapping stored in the local `manifest.json`.

OpenMM 8.6.1 Amber14 templates supplied hydrogens with explicit histidine
tautomers **before** metal ions were added. For the oxidized hypothesis,
His113 HE2 was then removed and the residue renamed HIN; this creates a
starting imidazolate geometry, not a parameterized residue. Water hydrogens
were generated independently and have an arbitrary orientation. No metal
bonds, bond orders, partial charges, or force field are supplied. The PDBs
are **not ready for QM or MD** and should not be interpreted as validated
oxidation-state assignments.

The four structures contain 231, 234, 232, and 235 atoms respectively. With
the conditional +2 charge bookkeeping in `CLUSTER_DESIGN.md`, their electron
counts are 963, 973, 964, and 974; the proposed doublet/singlet multiplicities
pass electron parity only, not electronic-state validation. The build audits
every mapped heavy atom and ion against the original source after writing;
maximum deviations were 0.000 Å at PDB precision. It also reports very close
inter-residue hydrogen pairs: **both water-present geometries have a 1.641 Å
His98 HE1–water H1 contact**, which requires water reorientation and further
inspection before a QM calculation. The 0.75 Å gross-overlap check is not a
complete steric or chemical validation. Checksums, scope and audit results
are in `cluster-build-record.json`; the full manifest includes atom mapping.

`prepare_sod3_water_orientations.py` produced two alternative starting water
orientations in ignored `source/derived/sod3-water-rotations-20261105/`. The
seeded search rotates only the two water hydrogens about the fixed deposited
oxygen and maximizes a simple minimum-distance score, using the explicit
element cutoffs in `water-orientation-record.json`. The closest water-H to
environment-H distances increased from 1.641 Å to 2.762 Å for the oxidized
starting structure and 2.492 Å for the reduced one. All other PDB lines are
unchanged, and water pair distances changed by less than 0.001 Å from PDB
rounding. **This is steric screening, not energy minimization**: hydrogen-bond
direction, metal coordination, occupancy and the physical water orientation
remain unvalidated. The candidates must still be reviewed and optimized in a
justified electronic/environment model before use.

Rebuild from the study directory with a *new* output directory using the
OpenMM study environment:

```bash
/home/s4mpl3bi4s/.cache/rust-tmp/gumol-study-venv/bin/python build_sod3_capped_clusters.py \
  source/2jlp.pdb source/derived/NEW-CLUSTER-DIRECTORY
```

The builder checks the original PDB checksum and refuses to overwrite an
existing output directory. PDB headers and hydrogen placement can depend on
software version and date; compare source mapping and audit results, not
just file hashes, when rebuilding.

## Prepared coordinate templates

`prepare_sod3_metal_templates.py` extracts chain A residues His96, His98,
His113, His121, His124, Asp127 and His163, zinc, water A2128 and either copper
alternate. Each is a 71-atom **uncapped, hydrogen-free coordinate template**
under ignored `source/derived/metal-site-templates/`, with checksums in
`template-record.json`. Both templates include the same deposited water for
comparison; it has not been assigned as a metal ligand. They are not directly
usable as QM input or an MD topology. The scripts reject a source checksum
mismatch and refuse to overwrite templates.

The old `examples/sod3_cu_zn_site.toml` uses a reduced **SOD1** parameter set,
not a validated SOD3 parameterization. It omits charges and impropers and
uses its own equilibrium-distance substitutions. Do not use it as a finished
SOD3 model. His113 in a bridged model requires a chemically appropriate
dual-coordinating state and charge treatment; selecting an ordinary singly
protonated histidine without checking the nitrogens would be insufficient.

## Tooling and remaining parameterization

An isolated conda-forge AmberTools 26 environment with Python 3.12 was created
at `/tmp/gumol-sod3-ambertools`; `MCPB.py -h` ran successfully. It is temporary
and can disappear. The package is not part of the Gumol distribution.
[MCPB.py](https://doi.org/10.1021/acs.jcim.5b00674) can derive bonded metal
models and charges from quantum calculations. The environment also contains
`sqm` and `quick`; the installed MCPB parser explicitly lists Gaussian and
GAMESS-US formats. A water-only QUICK-to-RESP path now works as described
below, but direct compatibility with MCPB's metal Hessian and charge-fitting
workflow has not been established. No
Gaussian/GAMESS-US executable or completed SOD3-specific calculation was
found in this session.
The selected package build and `MCPB.py` checksum are in `environment.json`.
To recreate the temporary environment with micromamba, use
`micromamba create -p /tmp/gumol-sod3-ambertools -c conda-forge ambertools=26 python=3.12`;
set `AMBERHOME` to that prefix when invoking its `MCPB.py` directly.

The serial `quick` executable also requires `QUICK_BASIS` to point to
`$AMBERHOME/AmberTools/src/quick/basis`. Using the
[QUICK tutorial](https://github.com/merzlab/QUICK-docs/blob/master/docs/source/hands-on-tutorials.rst)
water example, `quick_esp_resp_smoke.py` ran B3LYP/cc-pVDZ, produced a
nonempty electrostatic-potential grid, and passed its output to AmberTools
`antechamber -fi quick -c resp`. The result had charges −0.779762, +0.389881,
+0.389881 e and a zero sum; details and executable hashes are in
`quick-water-smoke.json`. The job is a **water tooling smoke test**, not a
validated SOD3 calculation, metal force field, MCPB import, or endorsement of
this method for the SOD3 cluster. Reproduce with a new ignored output path:

```bash
python quick_esp_resp_smoke.py --amberhome /tmp/gumol-sod3-ambertools \
  --output-dir source/derived/NEW-QUICK-SMOKE-DIRECTORY
```

`quick_open_shell_metal_smoke.py` separately ran an intentionally small,
unoptimized Cu/Zn/water model at UDFT B3LYP/3-21G, charge +4 and multiplicity
2. QUICK reported convergence after 51 cycles, 33 alpha and 32 beta electrons,
and normal termination; the recorded energy and hashes are in
`quick-open-shell-smoke.json`. This demonstrates an open-shell CPU calculation
with both elements, not a validated SOD3 geometry, electronic state, method,
spin-contamination check, Hessian or RESP charge fit. A separate UHF/3-21G
attempt on the same coordinates exhausted 100 SCF cycles while still reporting
normal termination and returning exit code zero. Consequently the scripted
check requires an explicit SCF convergence message and rejects that failure;
normal termination or exit status alone is insufficient.

For each proposed state, define and review the complete coordination graph,
explicit waters, protonation, oxidation, total cluster charge and electronic
state; construct capped small and larger charge-fitting models; then obtain
state-specific quantum-optimized geometries, Hessians and electrostatic
potential data. Use a compatible AmberTools/QM workflow to derive bonded and
charge parameters, followed by topology-level checks and independent validation
against geometry and relevant experimental data. The quantum method and spin
must be justified for the chosen metal state. A standard histidine template or
parameters optimized for SOD1 do not establish those quantities.

The same metal model must be applied consistently to each SOD3 comparison,
with sensitivity analysis for state and local electrostatics. N180A/R186A
changes residues near the active site; its local environment should be
explicitly evaluated rather than assumed identical. C195S and the inactive
control scaffolds remain truncated; R213G is outside the resolved crystal
coordinates. Tetramerization, missing termini, glycans and the full sequence
remain separate model-preparation gates.

## MCPB cutoff audit

`audit_sod3_mcpb_coordination.py` compares the recorded donor hypotheses with
the N/O/S/F/Cl/Br/I distance selection used by the installed MCPB.py step 1.
At its default 2.8 Å cutoff, all four starting clusters select Asp127 OD2 for
zinc in addition to the proposed Asp127 OD1; the oxidized water-present model
also selects water A2128 oxygen for copper. Both are **unassigned** in the
current hypotheses, not proven non-donors. The water-free models do not
select that water because it is absent.

In the oxidized water-present coordinates, a single geometric cutoff would
have to be at least 2.3644 Å to include all proposed donors and below 2.3923 Å
to exclude the unassigned water oxygen: a window of only about 0.028 Å. This
is a measurement on one rounded coordinate set, not a chemically justified
parameter choice or proof that the water does not coordinate. Do not choose
that narrow cutoff automatically. Review the coordination graph and the
water/OD2 hypotheses explicitly, and verify the generated MCPB fingerprint
and metal–ligand bonds against the selected state before proceeding. The
custom oxidized His113 imidazolate also requires a compatible residue/charge
model; standard histidine templates do not supply it. Full donor distances,
atom serials and input hashes are in `mcpb-coordination-audit.json`.
`verify_mcpb_donor_selection.py` additionally called the installed MCPB.py
selection routine on all four inputs: the union of selected donor atom ids
matched the independent audit in every case. This checks the selection code's
union only, not its generated per-metal bonds or the chemical assignments.
The verification and MCPB source checksum are recorded in
`mcpb-donor-union-verification.json`.

## Reduced-state MCPB model-generation probe

Running MCPB step 1 directly on the previously capped fragments failed because
MCPB attempted to cap an existing NME residue a second time. Instead,
`prepare_sod3_reduced_mcpb_probe.py` uses the uncapped, truncated 2JLP-derived
monomer, retains the two deposited disulfides, adds the missing terminal OXT
and places hydrogens with explicit ligand histidine choices. Metals are absent
during hydrogen placement. The metal-ion MOL2 types are placeholders, not
validated SOD3 force-field parameters.

For the **reduced, water-absent hypothesis only**, MCPB step 1 completed using
the alternate-A copper coordinates and a 2.4 Å diagnostic cutoff. The generated
standard fingerprint contains exactly the seven proposed Cu/Zn donor links.
MCPB's 102-atom small model and 199-atom large model each have a provisional
+2 charge and singlet multiplicity; independent atom/electron counts give 408
and 858 electrons, respectively. Those parity checks do not validate the
electronic state, charge assignment, cutoff, model chemistry or a force field.
The nearest copper-to-hydrogen separation in the hydrogenated protein is about
2.33 Å, to His113 HE2, and needs chemical review in the chosen state.

The ignored local output is `source/derived/sod3-reduced-mcpb-step1-verified-20261105/`;
the input and output hashes, selected tautomers, donor links and caveats are
recorded in `reduced-mcpb-step1.json`. The scaffold's ordered atom identities
and coordinates have a separate checksum that ignores generated PDB headers;
a newly regenerated scaffold reproduced that checksum. The generated Gaussian and GAMESS files
were renamed `.UNREVIEWED` to prevent mistaking them for approved jobs. No QM
calculation, optimization, Hessian, ESP, RESP charge fitting or parameter
validation was performed. The **oxidized bridged model remains unresolved**:
it needs a suitable His113 imidazolate representation and validated charge
handling. A successful reduced-state model-generation probe does not address
that requirement or the water/OD2 alternatives.

`audit_sod3_mcpb_geometry.py` separately checked the probe's stored artifact
hashes and compared every atom's element, order and coordinates between the
102-atom small PDB and its unreviewed Gaussian optimization input, and between
the 199-atom large PDB and its unreviewed Gaussian charge-fitting input. The
maximum difference was 0.000 Å at printed precision. The small-model force
constant input reads its geometry from the future optimization checkpoint; it
does not contain coordinates that can be compared now. Results are in
`reduced-mcpb-geometry-audit.json`. These mapping checks do not validate the
bond orders, protonation, quantum method, final geometry or force field.

To reproduce in a new output directory, use the pinned reference scaffold,
the OpenMM study Python environment and the temporary AmberTools environment:

```bash
python prepare_sod3_reduced_mcpb_probe.py source/derived/sod3-reference-scaffold.pdb \
  source/derived/NEW-REDUCED-PROBE --amberhome /tmp/gumol-sod3-ambertools --threads 2
```
