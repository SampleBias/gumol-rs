# Prospective force-driven constraint impulse diagnostic

Extend the fixed-cell comparison with a distinct three-particle fixture: a
12 u carbon bonded to a 1 u hydrogen at 1 Å, and to a 12 u unconstrained atom
by a harmonic bond. The independent fixture fixes coordinates, velocities,
spring constant and rest length. Evaluate the carbon–hydrogen position and
velocity projection terms separately against the dense NumPy reference at 1
and 2 fs. The independent script evaluates the harmonic force analytically at
both endpoint positions. Test an independently translated periodic image.

The fixed limits are `1e-8 Å` for each position, `1e-8 Å/fs` for each velocity,
and `0.002 kJ/mol` per component for each virial contribution and their sum.
Endpoint force components must agree within `1e-6 kJ/mol/nm`.
The result remains a candidate step-average diagnostic; it is not a validated
pressure time level, thermostat or barostat implementation.
