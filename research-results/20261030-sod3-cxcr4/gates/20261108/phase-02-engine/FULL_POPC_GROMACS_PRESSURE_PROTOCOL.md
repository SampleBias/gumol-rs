# Original-topology GROMACS molecular-pressure comparison

After the full POPC GPU pressure step and source-topology GROMACS force
comparisons pass, compare the GPU diagnostic's **pre-step** molecular
pressure to the two retained double-precision GROMACS calculations on the
original topology. First verify that the Gumol pre-step coordinates and cell
match the source GRO and that the source topology, GROMACS energy/force files,
saved GPU state and executable match their recorded hashes.

Extract the three diagonal GROMACS potential virial components from each
energy file. Convert the GROMACS virial convention to an atomic virial with
`-2*Vir`, then subtract each atom's force times its displacement from its
unwrapped molecular geometric centroid. Add molecular center-of-mass kinetic
stress reconstructed independently from the saved velocities and masses;
divide by the cell volume and convert to bar. Reconstruct molecules through
their topology bonds with cycle and periodic-image checks. Use GROMACS source
forces for the force-position term; this is independent of Gumol's virial and
force evaluation but shares the Amber atom mapping and masses. The original
source-to-Amber force and energy validation and paired 0.03/0.025 nm GROMACS
meshes are prerequisites, not independent configurations.

Require the two GROMACS molecular pressures to agree per axis within
`0.05 + 5e-5*|fine|` bar and Gumol versus the finer reference within
`0.1 + 1e-4*|fine|` bar. Record all terms, differences, command results,
hashes and failures. Reject non-finite inputs, changed source coordinates,
ambiguous molecular images or incorrect force/virial shapes. A negative
control that omits the centroid correction must differ from the reference by
at least 0.1 bar on one axis. Use one CPU thread and 2 GiB address-space and
180-second wall limits for GROMACS extraction workers.

This is a static virial reconstruction at one unrelaxed configuration. The
reference and Gumol both use the centroid transformation, so it does not
independently validate the strain derivative itself. A separate finite-strain
cross-check remains necessary, as do multiple physical systems, constrained
trajectory validation and ensemble sampling.
