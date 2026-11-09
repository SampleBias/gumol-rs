# Audit rigid-water constraints in the related cropped POPC fixtures

After discovering that the full Amber imports omitted water H–H constraints,
inspect the three previously used cropped POPC inputs (seeds 13061, 13079 and
13093). For each input, use the same explicit water-constraint audit and
require 8,273 atoms, 1,239 isolated three-site waters, 5,266 OpenMM initial
constraints, and 6,505 after adding the 1,239 H–H distances. Independently
run the Gumol constraint inventory and require its count to match 6,505. Pin
the exact topology, coordinates, audit helper and executable; record initial
water H–H distance errors and all failures. Use one CPU thread, 2 GiB virtual
address-space and 180 seconds per child.

This establishes the constraint-import scope of the prior diagnostic
preparations, not the correctness or equilibrium of their trajectories. It
does not invalidate static force/pressure comparisons solely because those
were performed on deliberately flexible reference systems, but their
preparation limitations must be stated accurately.
