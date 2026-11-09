# Cropped POPC Amber GPU force check

On a required CUDA device, evaluate the retained seed 13061 cropped POPC/water
Amber topology and coordinates (8,273 atoms), using an orthorhombic cell,
10 Å cutoff, order-6 PME, 0.5 Å target spacing and requested Ewald accuracy
1e-9. Enable a neighbor list and require both the pair and Coulomb device
execution counters to be (1, 0, 0). Compare every total force component to the
CPU result using 1e-5 + 1e-7 |CPU| kJ/mol/nm, and separately to the retained
OpenMM Reference direct-Ewald force array using the previously declared
0.01 + 1e-4 |reference| kJ/mol/nm. Compare Coulomb energy, every Coulomb force
and all nine atomic virial components against the CPU Coulomb solver using
1e-8 + 1e-8 |CPU| in internal units. Require finite results. Retain hashes,
device details, exit status, elapsed time and peak resident memory. Limit the
execution to 180 seconds and one CPU thread.

The GPU computes pair forces and Coulomb real space. Bonded terms, exclusion
corrections and the PME reciprocal mesh run on the CPU. This one static cropped
state shares an Amber topology with the reference and cannot validate its
conversion independently, membrane dynamics, other cells, GPU production
performance, or an NPT ensemble. The CPU/GPU Coulomb comparison is not an
independent reference for energy or virial.
