# GROMACS pressure comparison at the projected full-POPC state

The [first pressure comparison](full-popc-gromacs-pressure-20261109.json)
stopped at its coordinate identity check: Gumol's constraint setup projected
the starting positions, so they differ from the previously evaluated source
GRO by up to 0.001522 nm. Do not reuse the old GROMACS force or virial data.

Re-evaluate the actual saved pre-step coordinates with double-precision
GROMACS and the original source topology at the same two 0.03 and 0.025 nm
PME spacings and settings as the prior source reference. Use a G96 file with
9 decimal places in nm, generated with the original source atom labels and
cell. Require a GROMACS trajectory read-back to match every saved coordinate
within 1e-7 nm and the cell within 1e-7 nm; record the maximum difference.
Extract forces and diagonal potential virials for both meshes and apply the
same independent centroid/kinetic reconstruction, convergence, pressure and
negative-control limits as the [original protocol](FULL_POPC_GROMACS_PRESSURE_PROTOCOL.md).
Check finite outputs, atom and molecule mappings, source hashes, command
results and resource limits. Preserve the failed first attempt.

This avoids comparing different configurations but still tests one static,
unrelaxed state. The independently reconstructed centroid transform still
needs a separate finite-strain cross-check and does not establish dynamics or
ensemble validity.
