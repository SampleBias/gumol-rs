# Prospective constrained CSVR conditional-moment diagnostic

Use two independent force-free C–H dimers, each with one hydrogen-bond
constraint, 12 and 1 u masses, 1 Å length, an orthorhombic cell, and ten
kinetic degrees of freedom (12 Cartesian minus two constraints). Initialize
velocities tangent to both bond constraints. Use Gumol's actual constrained
velocity-Verlet setup and require that it reports exactly two constraints;
then explicitly set its system degrees of freedom to ten, as the enclosing
simulation normally does. Run one hundred 1 fs integration/CSVR applications
and verify finite states and bond lengths, separately from the distribution
test.

For the independent conditional reference, reset the same tangent velocities
before every CSVR application, with kinetic energy initially either half or
twice the canonical mean at 300 K. For each of these settings and coupling
ratios tau = 10 and 100 steps, use seeds 17, 42 and 1234, and draw 100,000
one-step outputs per seed. With E = K/(kBT), nu = 10, c = exp(-1/tau), and
initial energy E0, independently predict the conditional distribution
`E' = a * chi_square(nu, lambda)` with `a = (1-c)/2` and
`lambda = 2*c*E0/(1-c)`. Its mean is `a*(nu+lambda)`, variance
`2*a^2*(nu+2*lambda)`, and fourth cumulant `48*a^4*(nu+4*lambda)`.
Accept sample mean within six `sqrt(variance/N)` and sample variance within
six `sqrt((fourth_cumulant+2*variance^2)/N)` of those predictions. Require the
incorrect 12-degree mean to lie more than six mean standard errors away for
at least the tau=10 cases, proving sensitivity to constraint accounting.
Require all scaled velocities to remain tangent and finite. Record each result,
input/source/binary identities and failures, without adjusting limits.

This checks only conditional kinetic-energy moments and tangent velocity
scaling. The theoretical reference is independent of the implementation, but
it is not a trajectory comparison with another MD engine. It does not validate
thermostat/integrator splitting, equilibration, pressure coupling, membrane
statistics, or the completed application.
