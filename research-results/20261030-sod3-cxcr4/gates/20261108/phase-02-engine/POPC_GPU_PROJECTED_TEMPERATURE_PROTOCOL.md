# POPC GPU projected-temperature initialization follow-up

The original [ten-step compatibility check](popc-gpu-thermostat-smoke.json)
projected constrained velocities after drawing and rescaling them. Its first
saved temperature was 223.37 K despite a nominal 303.15 K initialization.
Do not treat this un-equilibrated result as membrane validation.

Add a separate, explicit experimental initialization that projects the
constraints, uniformly rescales the projected velocities to the requested
temperature, and then performs the existing initial velocity half-kick.
Require configured degrees of freedom, a finite positive target and finite,
nonzero initial temperature. Do not change the ordinary setup method or the
thermostat and pressure algorithms. Test that the force-free constrained
dimer reaches 300 K and remains tangent to its constraints after scaling;
test invalid degrees, nonfinite target and zero velocities. This initialization
is not a claim of equilibrium or a production default.

Repeat the original cropped-POPC ten-step GPU protocol using the same seed,
settings, checks and resource bound, but use the opt-in initialization.
Require the post-half-kick initial saved temperature to be within 5 K of
303.15 K and retain the original run and its source. This follow-up is not an
independent configuration or a physical membrane validation. Compare the
existing 3,000-step correctly configured thermostat examples separately to
ensure ordinary setup behavior has not changed.
