# Cropped POPC molecular-scaling compatibility

**One bounded CPU engineering step passed.** The
[protocol](POPC_MOLECULAR_COMPATIBILITY_PROTOCOL.md) used the retained seed
13061 cropped POPC/water Amber fixture and the repository's explicit order-6
PME import at requested accuracy 1e-9. The experimental molecular-scaling
barostat and saved-constraint monitor initialized 8,273 atoms in 1,273
molecules, prepared 6,505 constraint degrees of freedom and completed one
0.1 fs step. Initial energy, every force component, pressure, cell and scale
were finite. The saved-constraint monitor did not reject the step.

The [machine record](popc-molecular-compatibility.json) pins the input,
source and binary hashes and records a 12.18 s wall time and 275,260 KiB peak
RSS under the 120 s and 2 GiB limits. The recorded initial pressure components
were approximately 844, 1,229 and −1,002 bar. No independent pressure or
equilibration conclusion follows from these values. The process produced no
stderr warnings.

This is a reused cropped configuration and a single, unusually short
engineering step, not an independently prepared POPC system, a scientifically
parameterized membrane trajectory, a resource estimate for production, or
evidence for PME virial accuracy. It does not validate the force-field
conversion, thermostat, WALP23, GPU, membrane observables or ensemble. The
previous POPC geometry failure and all corresponding Phase 2 gates remain
open.
