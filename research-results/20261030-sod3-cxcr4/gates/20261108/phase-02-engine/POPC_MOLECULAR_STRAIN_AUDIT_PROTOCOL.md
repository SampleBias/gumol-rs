# POPC molecular-strain cutoff audit

Before using finite-strain energy differences as a molecular pressure
reference, audit cutoff crossings on the three retained post-constraint
cropped POPC/water states from the preceding energy/force comparison. These
are related configurations of one preparation, not independent membranes.

Regenerate each state using the exact pinned repository diagnostic and verify
the retained topology, coordinate, source and binary hashes. Independently
build bonded connected components from the OpenMM Amber topology; require
each component to occupy a contiguous atom range and the count to match the
Gumol report. Reconstruct each molecule through minimum-image bonded edges in
the saved orthorhombic cell, rejecting half-cell ambiguity, degenerate edges
and inconsistent cycles. This is a nearest-image assumption, not proof of the
physical structure.

For each state and each axis, test molecular-centroid strains of ±1e-5,
±1e-6, ±1e-7 and ±1e-8. Translate every whole molecule with its geometric
centroid and scale the corresponding cell axis. Determine whether each pair
is inside the 1 nm cutoff before and after each strain, using the corresponding
periodic cell. Count pairs that cross between the two strains, separately
counting non-exception pairs with nonzero Coulomb or Lennard-Jones interaction.
Record the closest unstrained active pair and a bounded list of crossing
examples. Check selected vectorized classifications against scalar distance
calculations and include a synthetic positive and negative control. Record
versions, pins, limits and results; cap each CPU run at one thread, 2 GiB and
120 s. All three states and controls must complete for the audit to complete.

Zero counted crossings at a tested strain only removes this one obstacle; it
does not establish finite-difference numerical convergence, correct pressure,
force-field import, membrane behavior or production sampling. Preserve the
previous atomic-strain audit and all earlier results.
