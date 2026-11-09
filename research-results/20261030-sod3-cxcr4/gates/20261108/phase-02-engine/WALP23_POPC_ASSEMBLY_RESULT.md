# Exploratory WALP23/Lipid21 POPC assembly

An **unminimized, exploratory** combined topology and coordinates have been
prepared from the cleaned capped WALP23 scaffold and the retained full Lipid21
POPC/water conversion. The placement aligned the peptide with the membrane
normal and removed whole overlapping molecules, including seven lipids from
each leaflet and 11 waters. The result contains 30,976 atoms, 114 lipids and
5,109 waters. Its minimum peptide–environment heavy-atom separation was
2.55 Å; this geometric screen does not establish a relaxed membrane.

The [first export](walp23-popc-assembly.json) failed its parameter audit.
[Investigation](walp23-popc-exception-audit.json) found 40,584 changed active
lipid exceptions, and a [representative pair](walp23-popc-pair-loss-inspection.json)
showed that merging the peptide exceptions caused the converter to suppress
lipid 1–4 interactions. The failed topology must not be used. The
[repair](walp23-popc-exception-repair.json) explicitly restored all 40,584
retained active lipid exceptions before export. The full audit then matched
102,298 exception pairs within 1.22e-9 in the checked parameter units,
119,745 bonded terms within their tolerances, and all retained source and
peptide LJ type-pair coefficients within their respective tolerances. A
separate [cross-pair audit](walp23-popc-cross-lj.json) checked all 144
peptide/environment type pairs against the selected mixing rule. Adversarial
tests detect changed coefficients, missing bonded multiplicity and periodic
overlaps.

The repaired assembly also passed a [static CPU/GPU force comparison and
independent ingredient bonded-term audit](WALP23_POPC_STATIC_RESULT.md).

The peptide uses ff14SB and the membrane uses the retained Lipid21 conversion;
this is an exploratory combination, not an accepted production force field.
No membrane minimization, equilibration, production ensemble or observable is
established by the assembly audit. The initial failed topology and its
diagnostics remain retained separately from the repaired candidate.
