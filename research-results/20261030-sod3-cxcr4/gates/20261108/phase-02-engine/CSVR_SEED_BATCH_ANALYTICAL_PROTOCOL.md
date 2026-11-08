# Seed-batch CSVR kinetic-energy distribution investigation

The recent 2 fs pressure-coupled studies produced a failed 512-seed point
comparison and a passing 2,048-seed replication. This targeted diagnostic was
designed after those results. It isolates the thermostat's kinetic-energy
sampling and cannot explain or validate the full interacting variable-cell
trajectory by itself.

Use two force-free constrained C–H dimers in a fixed 3 nm periodic cube, with
12/1 u masses, 0.1 nm bonds and ten degrees of freedom. Within each dimer C
and H have the same initial velocity, so the initial geometry has no relative
bond motion. Set C1/H1 velocity to `(0.18,0.01,0)` nm/ps and C2/H2 to
`(0,0.18,0)` nm/ps. Use 300 K, 2 fs and a 0.5 ps CSVR/v-rescale relaxation,
no COM removal and no pressure coupling. Compare Gumol's thermostat applied
to this fixed kinetic state with pinned double-precision GROMACS modular
velocity-Verlet/LINCS on the force-free system. Observe the initial kinetic
energy and energy after one and 100 thermostat steps. Verify the reference
output stage, reference settings, warnings, topology, finite values, kinetic
degrees of freedom and all input/binary hashes.

For each engine use four new batches of 1,024 positive distinct seed labels.
Generate them deterministically from the domain-separated SHA-256 scheme in
the [generator](../../../generate_phase02_csvr_seed_batches.py), with the
fixed string `gumol-csvr-seed-audit-20261108-v1`; separate engine domains and
reject collisions. The pseudorandomly selected labels are reproducible; they
do not prove that resulting streams are independent or identically
distributed. Also run two explicitly non-held-out diagnostic batches reusing
the respective 512 and 2,048 seed ranges from the earlier targeted and
replication studies. Do not pair individual engine trajectories.

For `E=K/(kBT)`, `nu=10`, initial `E0` and `c=exp(-steps*dt/tau)`, the
conditional kinetic-energy law is `a * chi_square(nu,lambda)`, where
`a=(1-c)/2` and `lambda=2*c*E0/(1-c)`. Independently calculate its mean,
variance, fourth cumulant and CDF using the Poisson mixture of central
chi-square distributions. For each batch, engine and time, compare the sample
mean and unbiased variance with the analytical values using six analytical
standard errors, and compare CDFs at mean minus one standard deviation, mean,
and mean plus one standard deviation using six binomial standard errors.
Use the finite-sample variance-of-sample-variance formula. Use each engine's
documented unit conversion and verify the initial reduced energy. Record all
checks and failures; require non-degenerate variance and seed uniqueness.
These generous investigation thresholds are not production equivalence
criteria or proof of seed independence. The analytical reference concerns
only the selected kinetic-energy marginal, with a deliberately restricted
velocity subspace and no physical forces, membrane, variable cell or study
model. Preserve incomplete outcomes and do not change settings or limits
after inspecting results. Reviewer selection remains deferred.
