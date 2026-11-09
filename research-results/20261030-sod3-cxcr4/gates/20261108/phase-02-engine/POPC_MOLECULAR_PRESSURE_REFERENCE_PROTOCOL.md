# Cropped POPC molecular pressure reference

On the seed-13061 post-constraint cropped POPC/water state, whose prior
molecular-strain audit found no endpoint cutoff crossings at 1e-7, compare
the actual CPU molecular-scaling pressure with OpenMM Reference direct
Ewald. This is one previously used state and a shared Amber topology, not
an independent membrane preparation or conversion audit.

Use the current order-6 Amber PME diagnostic at requested accuracy 1e-9,
0.5 Å spacing and a 10 Å cutoff, with its 0.1 fs monitored compatibility
step. Save pre-step coordinates, velocities, cell and molecular pressure.
Regenerate and verify the input and source identity against the prior
post-constraint reference. Reconstruct bonded molecules independently from
the OpenMM topology using the previous audit's nearest-image checks; require
the same contiguous groups and molecule count.

For each axis, compare membership relative to the *unstrained state* at
both signs of 1e-7 and 5e-8 molecular-centroid strain. Require zero crossings
for ordinary active non-exception interactions; a crossing fails the case.
Use OpenMM Reference direct Ewald with requested accuracy 1e-10, the same
cutoff, periodic exceptions and no dispersion correction. Form a molecular
pressure from center-of-mass kinetic stress plus central energy differences
under the corresponding cell and centroid strains. Verify OpenMM's energy
for whole and original images at the unstrained state agrees within
0.01 kJ/mol. Compare 1e-7 versus 5e-8 pressures within
`0.05 + 5e-5*|P_ref|` bar per axis. Compare Gumol's pressure with the 5e-8
result within `0.1 + 1e-4*|P_ref|` bar per axis. Record the full energies,
pressure components, zero-crossing checks, references, errors, versions,
resources and input/binary hashes.

Use one CPU thread, 2 GiB address space and a 120-second wall limit for each
axis-specific OpenMM worker, and the same limits for Gumol and cutoff audit.
Keep raw states temporary. A failure or nonconverged difference is retained;
do not change settings or tolerances after inspecting results. The check is
static and does not validate membrane dynamics, GPU, independent
force-field conversion, an NPT ensemble, WALP23 or study production.
