# SOD3 metal-cluster design for review

Status: **chemical hypotheses and conditional bookkeeping, not QM inputs or
force-field parameters**. Numbering is mature 2JLP chain A. The deposited
coordinates contain neither the hydrogens nor caps described below.

The later [Phase 3 calculations](../../20261108/phase-03-sod3/METAL_CLUSTER.md) implement these hypotheses on pinned small and large models and compare their local forces.

## Ligand protonation hypotheses

These assignments leave the proposed donor nitrogen without a ring hydrogen.
They follow the donor graph in `candidate-states.toml`; they are starting
choices for checking local hydrogen bonds, not experimentally established
protonation states. Amber's HID and HIE refer respectively to a proton on
ND1 and NE2. In particular, a standard HID or HIE cannot describe the
dual-coordinating imidazolate in the bridged hypothesis.

| Residue | Proposed metal donor | Proposed ring proton(s) | Neutral Amber name where applicable |
| --- | --- | --- | --- |
| His96 | Cu through ND1 | NE2 | HIE |
| His98 | Cu through NE2 | ND1 | HID |
| His113, oxidized model | Zn through ND1 and Cu through NE2 | neither | custom imidazolate, not HID/HIE |
| His113, reduced model | Zn through ND1 | NE2 | HIE |
| His121 | Zn through ND1 | NE2 | HIE |
| His124 | Zn through ND1 | NE2 | HIE |
| His163 | Cu through NE2 | ND1 | HID |

Asp127 is proposed as a deprotonated carboxylate donor to Zn. The neutral
histidine and carboxylate choices must be checked in the completed protein
environment, including nearby charges and hydrogen bonds. The SOD3 QM/MM
study reports a His113 bridge for Cu(II) and protonation at the epsilon
nitrogen after reduction; it does not validate a particular crystallographic
copper alternate for either state. [Lintuluoto et al.](https://doi.org/10.1021/acs.jpcb.7b03589)

## Conditional charge and spin starting points

For a *hypothetical* cluster containing only the two metal ions, the six
histidine side chains above, Asp127, electrically neutral backbone/capping
fragments, and zero or one neutral water, formal charge accounting gives:

| State | Cu + Zn | His113 | Asp127 | All other assumed fragments | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| oxidized bridged | +2 +2 | −1 | −1 | 0 | +2 |
| reduced unbridged | +1 +2 | 0 | −1 | 0 | +2 |

This is **not** an assignment for the existing uncapped coordinates or for a
future MCPB small/large model. A different truncation, extra charged residue,
protonated Asp, hydroxide instead of water, or charged cap changes the count.
Neutral water inclusion does not change the count, but its coordination is
unresolved. Build each complete capped model first and recalculate its charge
from the actual atoms and bond orders. Do not equate these formal bookkeeping
charges with atom-centered RESP charges.

For a model in which Cu(II) supplies the only unpaired electron, a doublet is
a candidate oxidized starting spin; a closed-shell singlet is a candidate
for a Cu(I)/Zn(II) model. Neither is an established assignment for the actual
cluster: verify electron count and multiplicity parity, inspect the electronic
solution and consider alternative states when justified. Method, basis set,
dispersion, environment, geometry constraints and QM software remain to be
chosen and validated. Unrestricted calculations require spin-contamination
checks. No QM input should be generated from these provisional numbers alone.

## Build sequence

1. Choose and record the exact small-model cut bonds and neutral caps, then
   produce atom-mapped hydrogenated structures for both states. Preserve the
   source and each atom's original identity, with explicit custom His113
   chemistry in the oxidized model.
2. Construct water-absent and neutral-water-present starting geometries for
   sensitivity. Record that A2128 is a deposited position, not an established
   Cu ligand. Check steric contacts and coordination; do not silently treat
   the water as hydroxide or infer its occupancy from a copper alternate.
3. Independently inspect molecular connectivity, donor protonation, charge,
   electron count and spin for each complete cluster. Audit atom and charge
   mapping to the larger charge-fitting model and the full protein.
4. Select a supported QM code and justified method; optimize each state,
   calculate and inspect frequencies/Hessians and electrostatic potentials,
   and evaluate convergence and geometry sensitivity before parameter fitting.
5. Fit and verify bonded terms and charges in an AmberTools-compatible workflow;
   compare optimized geometry and reference observables, build the full
   topology, and test stability. These steps remain unperformed.
