# Exploratory WALP23/POPC static reference results

The repaired 30,976-atom exploratory assembly passed the prespecified
[independent CPU comparison](walp23-popc-static-reference.json). The reference
was assembled from the peptide ff14SB XML and the retained Lipid21 source
Amber system, without reading the combined Amber topology. The source Amber
conversion was separately compared with the original GROMACS topology; it is
therefore a shared ingredient rather than a wholly independent lipid
parameterization.

OpenMM direct Ewald at requested accuracies 1e-9 and 1e-10 converged to a
maximum force-component difference of 5.10e-6 kJ/mol/nm. Against the tighter
reference, Gumol CPU passed all 92,928 force components, with a maximum
absolute difference of 0.003271 kJ/mol/nm and RMS difference 0.000305
kJ/mol/nm. The energy difference was 0.125 kJ/mol against a 2.879 kJ/mol
limit. Limits include a per-component relative allowance as specified in the
[protocol](WALP23_POPC_STATIC_REFERENCE_PROTOCOL.md).

The [device-required GPU comparison](walp23-popc-gpu.json) also passed all
force components against CPU and OpenMM on a GTX 1650, with no pair or
Coulomb fallback; CPU/GPU Coulomb energy, forces and all nine atomic virial
components passed their separate comparisons. This is a hybrid path: PME
reciprocal, corrections and bonded work remain on the CPU. GPU memory usage
was not measured, and the virial comparison is not an independent pressure
reference.

An [independent bonded-term audit](walp23-popc-xml-bonded-audit.json) matched
all 119,560 terms assembled from the ingredients and found that the 185 extra
exported torsions have zero force constants. The first failed exception export
and its correction are retained in the [assembly result](WALP23_POPC_ASSEMBLY_RESULT.md).

These results concern one artificial, unminimized configuration. They do not
establish equilibrated membrane behavior, pressure coupling, peptide tilt,
production ensembles or the WALP23/POPC scientific gate.
