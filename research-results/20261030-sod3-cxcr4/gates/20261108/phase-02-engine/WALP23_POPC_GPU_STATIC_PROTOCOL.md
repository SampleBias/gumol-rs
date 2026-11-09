# Exploratory WALP23/POPC GPU static comparison

Only after the independently assembled OpenMM direct-Ewald reference and
Gumol CPU static check pass, evaluate the same 30,976-atom exploratory
WALP23/POPC configuration on an actual CUDA device. Keep the prior 1 nm
cutoff, 0.05 nm target PME spacing, interpolation order 6 and requested 1e-9
accuracy. Enable a neighbor list and require strict mode, one successful GPU
pair evaluation and one successful Coulomb evaluation, without fallback.

Compare all GPU total force components to the retained Gumol CPU forces using
`1e-5 + 1e-7 |CPU|` kJ/mol/nm and to the independently assembled OpenMM
Reference forces using `0.01 + 1e-4 |reference|` kJ/mol/nm. Separately
compare device real-space plus CPU reciprocal Coulomb energy, all forces and
all nine atomic virial components to the CPU Coulomb solver with
`1e-8 + 1e-8 |CPU|` in internal units. Require finite values and a real device
result; pin inputs and executable, record driver, wall time and peak RSS, and
use one CPU thread with a 240-second wall bound. CUDA virtual mappings are not
address-space capped and peak VRAM is not measured.

This is a single unminimized exploratory state, not a validated physical
WALP23-in-POPC system, pressure-coupled trajectory, membrane reference,
production ensemble or throughput benchmark. Bonded, correction and PME
reciprocal work remain on the CPU; the CPU/GPU virial comparison is not an
independent pressure reference.
