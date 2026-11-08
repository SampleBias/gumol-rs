# Phase 2 pressure-coupling time-level audit

**Status: constrained-pressure gate remains open; matched-time comparisons failed.**
This document includes source inspection and links to reference comparisons.
The earlier [scaling audit](../BERENDSEN_SCALING_AUDIT.md) records measured
GROMACS discrepancies and the experimental reference-linear option.

In both Gumol Berendsen integrators, one call to `integrate` currently:

1. Saves the old positions and performs the first velocity half-kick.
2. Applies the previously stored cell scale to positions and the cell, then
   advances positions using the half-step velocities.
3. Projects positions onto the constraints and adds the projection displacement
   divided by the timestep to the half-step velocities.
4. Calls `system.pressure()` or `system.stress()` at those positions and
   velocities, and stores a new scale for the **following** integration step.
5. Computes new forces, completes the velocity kick, and projects velocities.

This order follows `gumol-sim/src/md/integrators.rs`; it is not a claim that
the pressure in step 4 is a validated full-step pressure. The system virial
does not contain constraint forces. When the external-temperature override is
absent, stress uses the instantaneous kinetic tensor of the then-current
velocities; pressure uses their instantaneous temperature. When the override
is set, the system properties use that temperature instead, and stress uses
an isotropic kinetic contribution. Those conventions must be matched when
constructing a reference or interpreting a pressure trace.

The new position guard checks the projected constrained distances before step
4. It does not reconstruct constraint impulses, add their virial, resolve
the time-level mismatch or persist a pressure history. In particular, adding
an instantaneous constraint virial from a different time level to the
current half-step kinetic and coordinate terms would not by itself establish a
consistent pressure tensor.

An opt-in fixed-cell velocity-Verlet diagnostic now records position and
velocity projection impulses separately; see the [development result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_IMPULSE_RESULT.md).
It does not feed either barostat. A [single-step SETTLE/LJ investigation](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CONSTRAINT_PRESSURE_SYNC_RESULT.md)
met its candidate step-average comparison limits against GROMACS at three
timesteps. That reused, fixed-cell case does not establish the instantaneous
or variable-cell pressure convention.

Variable-cell diagnostics now capture separate impulses, the feedback state
and both cell scales. Controlled periodic-image and independent prescribed-cell
projection tests pass; see the [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/CELL_SCALE_IMAGE_RESULT.md).
The [matched-time dimer comparison](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_TIME_SYNC_RESULT.md)
failed, as did a [held-out water comparison](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_FEEDBACK_RESULT.md)
of a proposed experimental pressure rule. The reference's saved water
coordinates are scaled relative to the projected Gumol coordinates. A new
[moving-water control and upstream source audit](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/BAROSTAT_OUTPUT_PHASE_RESULT.md)
identify the first-step saved-coordinate phase for the tested reference path;
post-hoc projection aligns the earlier coordinates but does not validate the
pressure or force time levels. The experimental rule was
withdrawn, and neither impulse is connected to the production barostats.
On a reused fixed-cell moving water, a separate independent rigid-body
calculation and the reference agree with the Gumol step-average impulse
diagnostic within the declared investigation limit; the [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/ROTATING_WATER_PRESSURE_RESULT.md)
does not establish variable-cell pressure timing.
For moving force-driven variable cells, the trace now matches an independent
dense calculation and a scaling-impulse pressure-difference hypothesis passes
paired GROMACS checks, including a three-step held-out fixture. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SCALED_FORCE_PRESSURE_RESULT.md)
records that the held-out comparison is between two reference trajectories;
it does not validate a complete Gumol pressure-coupled trajectory or absolute
pressure time level.

A separate Rust-only synchronized prototype now passes a prospective,
three-step force-driven Gumol/GROMACS comparison of saved state and absolute
pressure at 1 and 2 fs. Its [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_BAROSTAT_PROTOTYPE_RESULT.md)
defines the candidate time convention, failure handling and limitations. It is
not a production integrator, and it does not resolve the existing barostats'
earlier mismatch, thermostat interaction or membrane validation.
The prototype has since passed 100-step water and dimer checks. An uncapped
thermostat comparison failed; an explicitly reference-bounded diagnostic path
passed the reused fixture and a second geometry. The [result](../../research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/SYNC_LONG_THERMOSTAT_RESULT.md)
retains the failure and does not establish production thermostat sampling.

Next, extend the candidate convention to multiple interacting constrained
groups, periodic boundary crossings and additional force fields, and test
longer trajectories and the intended production thermostat. Membrane
equilibration, POPC and WALP23 observables, and the original existing-barostat
mismatch remain open. Keep the new pressure coupling diagnostic-only until
the relevant evidence passes.
