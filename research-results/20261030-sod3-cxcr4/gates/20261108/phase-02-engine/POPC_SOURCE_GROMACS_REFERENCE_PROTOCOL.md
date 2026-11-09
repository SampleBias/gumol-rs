# Full POPC source-topology comparison against double-precision GROMACS

Compare the retained, checksum-verified original Zenodo Lipid21 GROMACS
topology and coordinates (128 POPC and 5,120 waters, 32,512 atoms) with
Gumol's import of the existing normalized, explicit-pair-restored Amber
conversion. GROMACS must read the original topology directly, including all
45,568 `[ pairs_nb ]` terms; it must not read the converted Amber topology.
Use the same serialized initial coordinates and orthorhombic cell, checked
numerically before evaluation. The GROMACS source's FLEXIBLE water bonds and
angles match the converted Amber water parameters; no constraints are applied
in this static calculation. Use a 1 nm cutoff, unshifted cutoff Lennard-Jones,
no dispersion correction and 3D periodic PME. The Gumol arm uses order 6,
0.05 nm target mesh spacing and requested 1e-9 accuracy. Run the pinned
double-precision GROMACS CPU executable with order 6 at requested
1e-9 accuracy using target spacings 0.05 and 0.04 nm as a convergence check.

For every force component require `|Gumol - GROMACS fine| <= 0.01 +
0.0001 |GROMACS fine|` kJ/mol/nm. Require absolute total-energy difference
`<= 0.01 + 0.00001 |GROMACS fine|` kJ/mol. Require the two reference mesh
spacings to agree within `0.001 + 0.00001 |fine|` per force component and
`0.001 + 0.000001 |fine energy|` kJ/mol. Reject missing/non-finite data,
unmatched atom count/positions/cell and preprocessing failures. As a
sensitivity control, repeat GROMACS at the fine setting using a copy of the
source topology with `[ pairs_nb ]` entries omitted and require at least one
force component to exceed the Gumol/reference tolerance. This is deliberately
wrong topology and is not a physical model.

Use one CPU thread, a 2 GiB child address-space limit and 180-second wall
limit per computational process. Retain inputs, preprocessed settings,
warnings, command logs, hashes, maximum RSS and failures. A pass would be a
single static comparison on the full source system; it cannot establish
independent preparations, constraint or pressure dynamics, membrane ensemble
observables, WALP23, production performance or the complete force-field
inventory. If GROMACS settings or the 2 GiB limit prove infeasible, preserve
the failed attempt before specifying any follow-up.
