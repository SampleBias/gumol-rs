# Prospective constrained barostat timing comparison

Compare the existing isotropic and reference-linear semi-isotropic Gumol
barostats with pinned double-precision GROMACS 2024.5 at matching saved
timestamps, not by matching the first non-identity scale. Use a force-free
two-particle 12/1 u dimer with a 1 Å distance constraint, zero initial
velocities, coordinates `(10,10,10)` and `(10.8,10.6,10)` Å, and a 40 Å
cubic cell. Use 1 and 2 fs timesteps, three steps, reference pressure 100 bar,
compressibility `0.01 bar⁻¹`, coupling time 1 ps, pressure coupling every
step, no thermostat and no center-of-mass removal. Gumol coupling times are
1000 and 500 MD steps. These deliberately exaggerated settings are diagnostic
and are not suitable for production or a membrane.

At each of the four matched timestamps, record GROMACS and Gumol box lengths,
positions and velocities; record endpoint pressure and the Gumol trace of
applied scale, feedback pressure/stress and next scale. Check GROMACS reports
LINCS and allow only its known Berendsen-ensemble warning. Require all values
finite, consistent atom ordering, exactly four time rows and the expected
labels and units. Predeclare absolute investigation limits of `1e-6 Å` for
each box length, `1e-5 Å` for each position, `1e-6 Å/fs` for each velocity and
`0.005 bar` for the scalar endpoint pressure difference. Record every failure
without shifting frames or changing tolerances. Report constraint-impulse
traces separately; do not add them to barostat feedback in this investigation.

The matched pressure quantities have a known limitation: GROMACS may include
constraint contributions that the current Gumol system pressure omits, and
the captured Gumol feedback occurs before the final velocity projection. A
failure identifies a timing or physical-convention mismatch, not its cause.
This is a small fixed-topology diagnostic without thermostat, realistic
interactions or membrane physics, not a production validation.
