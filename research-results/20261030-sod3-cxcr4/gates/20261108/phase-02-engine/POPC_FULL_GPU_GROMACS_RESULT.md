# Full POPC GPU comparison against the original GROMACS topology

The 32,512-atom Lipid21 POPC/water state passed the
[device-required comparison](popc-full-gpu-gromacs.json) on the GTX 1650.
The GPU pair and Coulomb counters were each `(1, 0, 0)`: one completed
evaluation, no fallback and no error. All 97,536 GPU total-force components
passed the predeclared limits against both Gumol CPU and the converged
double-precision GROMACS reference. The largest component difference was
9.41e-8 kJ/mol/nm against Gumol CPU and 0.0141 kJ/mol/nm against GROMACS;
the GROMACS limit includes a relative term. GROMACS evaluated the original
source topology, including its explicit special pairs, as documented in the
[CPU source-topology investigation](POPC_SOURCE_GROMACS_RESULT.md).

The separate GPU real-space plus CPU-reciprocal Coulomb calculation also met
the prescribed CPU-comparison limits for energy, every force and all nine
atomic virial components. This is a CPU/GPU interface check, not an independent
reference for Coulomb virial. The device run took 65.0 seconds and peaked at
1,611,324 KiB process RSS. It included separate CPU and GPU Coulomb
evaluations and is not a production benchmark. GPU VRAM usage was not measured.

This is one static system and one GPU. Bonded terms, special-pair corrections,
virial and the PME reciprocal mesh remain on the CPU. The result does not
validate full GPU energy, pressure-coupled dynamics, membrane observables,
WALP23, production ensemble sampling or an intended hardware selection.
