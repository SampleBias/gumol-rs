# Correct and verify cropped POPC preparation water constraints

After the water audit showed that the existing preparation omitted the water
H–H constraints, amend the reusable preparation script to explicitly add and
verify them from the imported O–H and angle targets. Keep the existing crop,
force field, minimizer, 1,000-iteration cap, force and geometry screens; add
an all-constraint relative-distance bound of 1e-4 in memory and after restart
serialization. Verify the number of water molecules matches the number
reconstructed and record the number of constraints added and final count.

Run the modified script on the same pinned full source Amber topology and
coordinates using one CPU thread, a 4 GiB virtual-address-space cap and a
300-second wall limit. Require a complete fixture report, the documented
source identities, 8,273 atoms, 1,239 explicit water H–H constraints and
6,505 total constraints, finite output and all existing coarse screens.
Reopen the saved restart and independently reconstruct and check the same
constraints. Retain stdout, stderr, resource use, hashes and any failure.
Preserve the original preparation script and earlier fixture reports.

This verifies that the engineering fixture now has the intended rigid-water
geometry. The cropped patch is artificial and the minimizer remains bounded;
no membrane equilibration, production force field or ensemble is accepted.
