# Prospective multi-seed constrained CSVR comparison

Compare Gumol and pinned double-precision GROMACS 2024.5 for two force-free
C–H dimers with two holonomic 0.1 nm bonds, masses 12/1 u, in a fixed 3 nm
orthorhombic cell. Use the previously recorded four-atom boundary-crossing
coordinate/velocity fixture, no COM removal, no external forces, constraints
with SHAKE/RATTLE in Gumol and LINCS in GROMACS, velocity Verlet, 2 fs,
CSVR/v-rescale 300 K and 0.1 ps relaxation, with thermostat application every
step. Verify reference output says ten kinetic degrees of freedom. The five
thermostat seeds are 17, 42, 1234, 2027 and 76543 in each engine; streams are
not equivalent and are not paired samples. Run 120,000 steps per seed, discard
the first 20,000, and retain every tenth step thereafter (10,000 samples per
replicate, 200 ps analyzed). Periodic boundary crossings and initial constraint
projection are part of this synthetic fixture.

For each engine, pool the five equal-length post-equilibration trajectories and
calculate the mean and population variance of total K/(kBT), and its empirical
CDF at 2.5, 5 and 7.5. The independent canonical reference is Gamma(shape=5,
scale=1), with mean and variance 5 and integer-shape CDF
`1-exp(-x)*sum(x^j/j!, j=0..4)`. Prespecified investigation limits are absolute
errors <= 0.5 for mean, <= 1.0 for variance, and <= 0.06 for each CDF. Require
engine-to-engine differences <= 0.6 for means, <= 1.2 for variances, and <=
0.08 for each CDF. Require finite nonnegative sampled energy, identical sample
count and times, active constraints, recorded per-seed summaries, and no
unexpected reference warnings. Persist failures, reference warnings, commands,
versions, source/binary hashes and retained artifact hashes. Do not adjust
limits after seeing results. These practical investigation limits are not
confidence intervals; time samples are correlated and seed identity does not
prove statistical independence.

This tests kinetic-energy marginal sampling of an ideal constrained fixture,
not coordinate ensemble mixing, stochastic trajectory identity, interacting
systems, pressure coupling, membranes, study models, or final independent
application validation. Do not interpret a pass as production validation.
