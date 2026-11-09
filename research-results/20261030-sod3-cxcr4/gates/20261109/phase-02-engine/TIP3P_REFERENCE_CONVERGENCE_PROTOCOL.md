# TIP3P direct-Ewald reference convergence check

For the minimized 1 and 2 fs captures, independently recompute the initial
and final saved states using the XML water force field and OpenMM Reference
direct Ewald at requested accuracies 1e-9 and 1e-10. Use the same 0.7 nm
cutoff, explicit rigid-water model, no dispersion correction, molecular
centroid finite-strain pressure calculation and baseline-aware cutoff
correction as the trajectory reference. These four states are related and do
not establish independent starting configurations.

Require every force component to agree within `0.001 + 1e-5 |fine|`
kJ/mol/nm, each diagonal pressure within `0.05 + 1e-5 |fine|` bar, and
potential energy within `0.001 + 1e-6 |fine|` kJ/mol. Reject nonfinite or
incomplete states, retain cutoff counts, input identities, versions and any
failure. Use one CPU thread, a 2 GiB virtual-address-space and 180-second
wall limit. This checks sensitivity to reference electrostatic accuracy at
four states; it does not establish a trajectory, ensemble or membrane result.
