# WALP23/POPC explicit-exception repair follow-up

The [first assembly](walp23-popc-assembly.json) failed its retained-exception
audit. An independent [pair audit](walp23-popc-exception-audit.json) found
40,584 changes to charge products and epsilon values. A [representative
inspection](walp23-popc-pair-loss-inspection.json) showed an active lipid
1–4 pair's SCEE/SCNB changed from approximately 1.2/2 to 1e10/1e10.
ParmEd's combined structure contains explicit peptide exceptions, while the
source Amber structure exposes its lipid 1–4 terms through torsions rather
than its `adjusts` list; export consequently treats missing lipid adjustments
as excluded. The failed assembly must not be used for simulation.

For the same exploratory placement and fixed criteria, explicitly add each
retained active source nonbonded exception to the combined structure before
Amber export. Derive the charge scale and LJ parameters from the independently
read source exception and particle charges. Reject unrepresentable charge
products and duplicated pairs. Preserve peptide exceptions, the earlier
failure and the full original audit. Repeat all original particle, exception,
bonded and A/B coefficient checks without loosening tolerances. A pass remains
an unminimized assembly audit, not membrane or production validation.
