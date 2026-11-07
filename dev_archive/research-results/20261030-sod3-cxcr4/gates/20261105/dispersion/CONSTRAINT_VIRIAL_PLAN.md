# Constraint-virial implementation and validation plan

Status: **not implemented**. The rotating-dimer example in the [dispersion record](../../../../../../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/README.md) gives
a reproducible failing pressure case and an independent GROMACS comparison.
Do not use this sketch as a production formula without the timing and
finite-step checks below.

For a distance constraint between atoms i and j, define the minimum-image
separation `r = x_i - x_j` and relative velocity `v = v_i - v_j`. At a
constraint-consistent state, continuous mechanics requires
`r · (a_i - a_j) + v · v = 0`. For an isolated dimer with no applied forces,
the constraint forces produce virial trace `-mu * |v|²`, where `mu` is the
reduced mass. This is the analytical check used by the example.

For multiple constraints, solving each pair independently is generally wrong:
constraints sharing atoms couple their multipliers. A candidate implementation
would solve the coupled acceleration constraints using the current nonconstraint
forces, masses, positions and velocities, and add the resulting constraint
virial tensor to the stress. Alternatively, derive a virial directly from the
discrete SHAKE/RATTLE and SETTLE impulses. Either approach requires a careful
derivation of signs, periodic images and the time at which the barostat expects
the virial; the continuous constraint force is not automatically equivalent to
a particular discrete integrator's pressure estimator.

The current anisotropic integrator evaluates stress after correcting positions
and half-step velocities but before recomputing forces at the new positions.
It must be established whether that ordering supplies a time-consistent stress
before changing the barostat. Account explicitly for thermostat and cell-scaling
operations and for both ordinary hydrogen-bond constraints and rigid waters.

Validation should include, with tolerances set before evaluating results:

1. The stationary-center-of-mass rotating dimer in this directory, comparing
   scalar pressure and the full stress tensor to the analytic result and
   GROMACS. Include nonzero center-of-mass translation and periodic crossings.
2. A coupled-constraint three-site water with different orientations and
   velocities, followed by water under nonzero external and nonbonded forces.
   Compare the constraint virial and pressure tensor with an independent engine.
3. Several shared-atom hydrogen bonds, mass asymmetry, and both SETTLE and SHAKE
   fallback paths. Check constraint distances and velocity projection as well
   as momentum conservation.
4. Timestep convergence and independently matched constrained NVE/NVT
   trajectories. Compare pressures at the same time level and coordinates;
   do not infer pressure from a GROMACS `mdrun -rerun`, which omits it.
5. Only after those checks, independently seeded semi-isotropic membrane
   equilibration and observable comparisons, with the chosen dispersion
   convention, cutoff and pressure-coupling limitations recorded.

Keep the default behavior and public API compatibility explicit. A passing
two-particle test alone cannot validate constrained water or the membrane
barostat. The existing `amber_dispersion_correction` option addresses a
different long-range term and must not be presented as a constraint fix.
