# Trace the first finer-PME TIP3P replay force failure

Reproduce each failed finer-mesh uninterrupted OpenMM replay from its same
initial saved state using the unchanged XML force field, direct Ewald,
cutoff-corrected pressure, thermostat and constrained integration sequence.
Stop at the first force-component limit failure; require it to match the
previously recorded step for that timestep. At that frame, compare ordinary
pair cutoff membership in the independently evolved OpenMM state and the
Gumol state, identify any pairs that lie on opposite sides of the 0.7 nm
cutoff, and record the closest pairs involving atoms with failed force
components. Independently evaluate OpenMM forces at the exact Gumol state and
apply the original same-state force limits. Record maximum differences,
failed component indices, particle separations, state hashes, resources and
any failure. Use one CPU thread, 2 GiB virtual-address-space and 300 seconds
per worker.

This failure-driven diagnosis cannot prove all causes of long-trajectory
divergence, erase earlier failures or establish ensemble behavior. It may
distinguish a discontinuous cutoff membership change from a same-state force
discrepancy at the first failing frame.
