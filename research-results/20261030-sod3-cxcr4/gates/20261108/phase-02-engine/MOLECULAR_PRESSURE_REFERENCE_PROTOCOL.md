# Molecular pressure reference for geometry-preserving scaling

Investigate, without changing Gumol dynamics, a molecular-scaling alternative
to atomwise cell scaling. Under a diagonal cell change, translate every atom
in each molecule by the displacement of that molecule's geometric centroid,
preserving internal coordinates. The corresponding diagonal instantaneous
molecular pressure uses center-of-mass kinetic energy and the derivative of
potential energy with respect to an axis-specific molecular cell scale.
OpenMM documents this scaling and molecular pressure convention in its
[standard forces theory](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html#montecarlobarostat)
and [anisotropic barostat API](https://docs.openmm.org/development/api-python/generated/openmm.openmm.MonteCarloAnisotropicBarostat.html).

Use the existing synthetic interacting 12 Da center/three 1 Da terminal
branch and one 12 Da X particle, with only C–X LJ sigma 0.30 nm, epsilon
0.40 kJ/mol and periodic cutoff 0.8 nm, and binary32-rounded 0.109 nm branch
constraints. Construct three distinct, noncollinear branch orientations,
particle displacements, orthorhombic cells and nonzero velocities. Include a
molecule crossing a periodic boundary and a translated periodic-image control.
Project the initial velocities to the constrained manifold. Use OpenMM
Reference and its `MonteCarloAnisotropicBarostat` in rigid-molecule mode with
frequency zero to report diagonal molecular pressures without taking a
barostat step. Require its detected molecule grouping to match the fixture.

Compute the same pressure independently with NumPy: form mass-weighted
molecular velocities, evaluate the analytic LJ force, and apply geometric
centroid scaling to obtain each diagonal force virial. Also independently
finite-difference the analytic LJ energy with centroid translations and a
matching cell-axis scale at increments 1e-4 and 1e-5. Require analytic and
finite-difference pressures to agree within 1e-5 bar and OpenMM within
1e-4 bar for every diagonal component; verify invariance under the specified
whole-molecule lattice translation within 1e-4 bar. A control using atomic
instead of molecular kinetic and virial expressions must differ from the
molecular result by at least 1e-3 bar in some component in each case.
Detect cutoff/image ambiguities and nonfinite input. Record per-case results,
versions and hashes; all checks must pass.

This is a static synthetic pressure calculation. It does not implement or
validate a Gumol barostat, a pressure-coupled trajectory, thermostat,
production ensemble, force field or membrane system.
