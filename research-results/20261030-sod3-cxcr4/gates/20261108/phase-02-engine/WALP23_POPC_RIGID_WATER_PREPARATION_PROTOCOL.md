# Corrected rigid-water WALP23/POPC preparation

The prior preparation requested rigid water but did not constrain water H–H
distances. Starting from the last saved exploratory coordinates, explicitly
add the 5,109 missing water H–H constraints using the audited O–H and angle
targets. Require 24,867 total constraints, project the input onto them, and
repeat the fixed-cell restrained OpenMM CPU minimization with the original
peptide-heavy restraint targets. Retain the prior 1 nm cutoff, PME accuracy
1e-6, no dispersion correction, 75-iteration cap, 10 kJ/mol/nm target, one CPU
thread, 4 GiB virtual address limit and 180-second wall limit.

Require finite positions, forces and energies, decreasing post-projection
energy, maximum relative error at most 1e-4 over **all 24,867** constraints,
minimum intermolecular heavy-atom distance at least 2 Å and maximum
unprojected force at most 2,500 kJ/mol/nm. Separately verify the serialized
restart with the corrected constraint list before use. Record the added
water count, inputs, output hashes, runtime and memory, and preserve failures.
This is still restrained exploratory cleanup rather than evidence of
convergence, membrane equilibration or a correct ensemble.
