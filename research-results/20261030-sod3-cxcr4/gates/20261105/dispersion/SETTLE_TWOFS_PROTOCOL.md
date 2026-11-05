# Short 2 fs force-driven constrained dynamics check

Prespecified before comparing Gumol's 2 fs trajectory: initialize Gumol's
velocity-Verlet integrator from the full-precision initial frame of the
existing GROMACS `settle-lj` 2 fs run. The synthetic system has three water
distance constraints, one external Lennard-Jones particle, a fixed 3 nm box,
and no thermostat, barostat, electrostatics or other physical forces. Compare
coordinates and full-step velocities at the initial frame and every ten steps
through step 100, covering 0.2 ps.

For this diagnostic, investigate any maximum absolute coordinate component
difference above 1e-5 Å or velocity component difference above 1e-6 Å/fs over
the sampled frames. These are numerical investigation triggers, not validated
production or membrane tolerances. Normal initial constraint preparation is
allowed in Gumol. The reference trajectory was generated before this protocol;
the thresholds were set before running the Gumol trajectory comparison.
Record failures without changing thresholds after viewing the result.

A pass checks only this short, synthetic trajectory. It does not establish
long-term energy drift, statistical mechanics, physical water parameters,
electrostatics, temperature control, membrane properties, or pressure-coupled
dynamics. Use independent inputs and longer tests before production.
