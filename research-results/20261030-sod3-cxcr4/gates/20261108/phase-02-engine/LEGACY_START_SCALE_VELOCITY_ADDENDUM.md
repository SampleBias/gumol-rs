# Velocity output phase clarification

The first setup stopped before any Gumol/reference numerical comparison: it
incorrectly required GROMACS's step-zero output velocity to equal the raw input
velocity. The pinned modular velocity-Verlet workflow reports velocities after
an initial force half-kick and constraint projection; the existing synchronized
prototype already implements that setup convention. Position and force output
remain at the saved timestamp.

Before comparing, obtain a velocity at that output phase by cloning each Gumol
saved state and applying the synchronized prototype's setup (half-kick and
velocity constraint projection) to the clone. Keep and report the unmodified
legacy velocity as well. This projection is for observation only: it cannot
affect either legacy trajectory, its feedback or the reference. Confirm the
raw initial Gumol velocities and reference positions against the input fixture,
then compare the phase-aligned output velocities using the original limit.
This is a setup clarification made after inspecting the initial reference
output, not a preregistered phase conversion; retain the failed setup record,
original example and validator. No comparison limit or physical setting is
changed. Pressure remains diagnostic only.
