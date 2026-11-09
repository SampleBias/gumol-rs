# Full POPC GPU pressure and original-topology references

One experimental 0.1 fs constrained pressure/thermostat step completed on the
GTX 1650 with all 25,856 constraints monitored and two pair and two Coulomb
GPU evaluations without fallback. The [device record](full-popc-gpu-pressure-water-followup-20261109.json)
measured initial pressure components of 278.021, 461.606 and 341.502 bar.
The initial state is unrelaxed; these are instantaneous engineering values,
not validated equilibrium pressure. The 82.6-second run used 1,782,020 KiB
peak host RSS; peak GPU memory was not measured.

The [first attempt](full-popc-gpu-pressure-20261109.json) failed its thermostat
degrees-of-freedom guard. An independent [constraint audit](rigid-water-audit-serialization-followup-20261109.json)
found that OpenMM's Amber import created 20,736 hydrogen-bond constraints but
omitted the H–H constraint in each of 5,120 waters; Gumol's constraint model
includes them. The follow-up used the corrected count. The separate audit's
first run failed during JSON serialization and remains preserved.

At the actual projected pre-step coordinates, double-precision GROMACS using
the original source topology and two converged PME meshes yielded molecular
pressures of 278.008, 461.592 and 341.487 bar. All three Gumol differences
were below 0.016 bar and the predeclared limits. The [comparison record](full-popc-gromacs-periodic-pressure-20261109.json)
includes the independent GROMACS virial, source forces, molecular centroid
correction and kinetic stress. Its first attempt incorrectly assumed
constraint setup would leave positions unchanged; a second rejected a
periodically wrapped coordinate read-back. Both failures remain preserved.
The passing read-back agreed modulo the cell within 5e-10 nm.

An independent normal-axis finite-strain energy check passed after two
separately retained failures. At 12-decimal coordinate precision, the
[follow-up](full-popc-gromacs-strain-g96-spacing-20261109.json) gave 341.48678
bar, within 0.00017 bar of the GROMACS virial reconstruction; the two strain
sizes differed by 0.00111 bar. Correcting the 159 and 79 ordinary pair
cutoff crossings was essential. The earlier 9-decimal calculation failed
strain convergence, and the first 12-decimal file failed preprocessing due to
missing field separators. The successful run decoded double-precision TRR
coordinates and cell to verify the actual serialized endpoints.

These are one projected, unrelaxed configuration and one step. The
finite-strain check covers the normal axis, while the virial reconstruction
covers all three. This evidence does not establish longer constrained
trajectories, thermostat statistics, correct NPT sampling, membrane
observables, production settings or suitable production throughput.
