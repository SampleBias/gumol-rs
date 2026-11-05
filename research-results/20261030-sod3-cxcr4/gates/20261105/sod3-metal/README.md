# SOD3 copper–zinc model preparation

Status: **coordinate templates and model hypotheses only**. No metal-site
force field, QM calculation, complete protein construct or production-ready
topology has been produced. The candidate variants have not been ranked.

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

The [SOD3 QM/MM study by Luo et al.](https://doi.org/10.1021/acs.jpcb.7b03589)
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
GAMESS-US formats, and direct compatibility of those bundled tools with the
required Hessian and charge-fitting workflow has not been established. No
Gaussian/GAMESS-US executable or completed SOD3-specific calculation was
found in this session.
The selected package build and `MCPB.py` checksum are in `environment.json`.
To recreate the temporary environment with micromamba, use
`micromamba create -p /tmp/gumol-sod3-ambertools -c conda-forge ambertools=26 python=3.12`;
set `AMBERHOME` to that prefix when invoking its `MCPB.py` directly.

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
