# Prospective conditional CSVR timing check on constrained water

Use the previously reference-tested moving SETTLE water and external LJ probe
(`sync-barostat-fixture.gro`, `settle-lj.top`), pinned double-precision
GROMACS 2024.5, no COM removal, and a 3 nm cell. The water has three geometry
constraints; the four-particle system has nine kinetic degrees of freedom.
For each of 1 fs and 2 fs, compare one no-thermostat reference step and eight
CSVR/v-rescale reference steps from seed labels 8011–8018. Use 300 K, 0.5 ps
thermostat time, the experimental semi-isotropic 1.3 ps Berendsen pressure
relaxation, 0.003 bar^-1 compressibility, 110/90 bar targets, no dispersion
correction and 0.8 nm unshifted O–probe LJ cutoff. The reference neighbor list
is 1.0 nm and rebuilt every step. These are synthetic diagnostic settings.

The engines do not share stochastic noise. Infer one positive scalar velocity
scale from only the reference probe's post-step x coordinate and box scale,
using the no-thermostat Gumol starting x, velocity and force with the explicit
velocity-Verlet drift equation. This x coordinate is a fitted quantity, not an
independent success check. Supply the inferred scalar to the existing Gumol
experimental sequence for one step by selecting an uncapped Berendsen
thermostat target at tau=1 that yields exactly that scale; this is a diagnostic
injection, not a CSVR implementation or production thermostat. No Gumol
production defaults are modified. Require the scale to be finite, positive,
between 0.1 and 5, and a non-negligible initial probe velocity.

Check the independently held-out probe y/z coordinates, all water coordinates,
all saved velocities, physical forces, all box lengths and all nine absolute
pressure components at the initial saved state. Check final coordinates,
velocities, forces and cell after one step. Match the no-thermostat control
without fitting. Each non-fitted component must agree within 1e-6 nm for
positions and box, 1e-4 nm/ps for velocities, 1e-5 kJ/mol/nm for forces and
0.005 bar for pressure. Require at least one thermostat scale to differ from 1
by more than 0.02 at each timestep, an initial probe x velocity magnitude
above 0.001 nm/ps, and at least one case per timestep where setting the scale
to 1 changes initial pressure by more than 1e-5 bar and final force by more
than 1e-6 kJ/mol/nm. Verify reference frame stages, time, SETTLE path and exact expected
warnings. Preserve inputs, warnings, source/binary hashes, fitted scales,
failed checks and setup errors. Do not tune limits after observation.

This is a conditional, one-step consistency investigation: the fitted scale
comes from the same reference step, so the test is not an independent
stochastic trajectory or a test of canonical sampling. It does not establish
long-time behavior, statistically match thermostat distributions, validate
legacy barostats or membranes, or approve study production.
