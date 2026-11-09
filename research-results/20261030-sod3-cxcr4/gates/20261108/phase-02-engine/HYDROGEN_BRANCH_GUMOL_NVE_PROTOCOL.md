# Actual Gumol constrained hydrogen-branch NVE comparison

Run the repository's ordinary CPU `VelocityVerlet` with hydrogen-bond
constraints, using the tetrahedral heavy-center/three-terminal branch from
the preceding investigation and one additional 12 Da particle. Use a
zero-energy harmonic C–H term only to specify the three fixed bond lengths;
add an independently parameterized C–X Lennard-Jones interaction with
sigma 0.30 nm, epsilon 0.40 kJ/mol and cutoff 0.8 nm. The branch starts
across a periodic x boundary and X starts 0.36 nm from its center. The
two orthorhombic cells and nonzero initial velocities are specified in the
example; the C–H target in both engines is the binary32-rounded 0.109 nm.

For each cell and 1/2 fs timestep, run 2,000 steps. Initialize an OpenMM
Reference custom velocity-Verlet integrator with Gumol's saved post-setup
positions and velocities; implement kick, drift, position correction,
second kick and velocity constraints in OpenMM. Use corresponding periodic
cutoff Lennard-Jones and no other interactions. Compare every step's
positions, velocities, force components, energy and bond lengths, using
the same periodic images. Set prior limits of 1e-5 nm position, 1e-4 nm/ps
velocity, 1e-4 kJ/mol/nm force, 1e-5 kJ/mol potential energy, and 1e-8 nm
bond error in either engine. Require total-energy drift below 5e-4 kJ/mol in
each engine; require initial physical force >1e-3 kJ/mol/nm. Check all values
are finite and fail on incomplete frames or subprocess errors. Record maxima,
first failing steps, and checkpoints every 100 steps. Four cases must pass.

Keep raw trajectories transient. Save source and executable hashes,
reference version and numerical results. This is a small NVE synthetic
calculation; it does not validate thermostat, pressure, force-field import,
GPU, membrane dynamics, real study models or any production ensemble.
