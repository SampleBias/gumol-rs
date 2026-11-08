# Targeted 2 fs CSVR/variable-cell multiseed investigation

The earlier 64-seed comparison failed its `0.02 nm/ps` mean-velocity bound
at step 100 for C1 x, C2 y and H2 y. Its later 256-seed point-estimate
follow-up passed. Neither outcome is superseded by this targeted study, which
was designed after seeing both results.

Use the same two interacting constrained dimers and 3 nm cubic fixture as
the original comparison, plus the separate three-dimensional `slanted` dimer
geometry used in the deterministic pressure investigation. For both, use the
same pinned double-precision GROMACS 2024.5 and experimental Gumol sequence,
100 steps at 2 fs, 300 K stochastic velocity rescaling (0.5 ps relaxation),
semi-isotropic Berendsen pressure coupling (110/90 bar, 0.003 bar^-1,
1.3 ps relaxation), 0.8 nm unshifted LJ cutoff and every-step neighbor update.
Disable COM removal and dispersion corrections. These deliberately strong
pressure settings are diagnostic, not production membrane parameters. Save
steps 0, 50 and 100. Verify the exact processed reference settings, modular
velocity-Verlet/LINCS path, the expected COM and Berendsen warnings, input and
executable pins, finite states, nonzero forces and cell changes.

For the original fixture, use 512 distinct Gumol seed labels `10001..10512`
and 512 distinct GROMACS labels `20001..20512`. For the slanted fixture use
128 Gumol labels `30001..30128` and 128 GROMACS labels `40001..40128`. Each
engine's draws are analyzed as an unpaired ensemble: distinct seed labels and
different pseudorandom algorithms do not by themselves prove independent or
identically distributed streams. Do not match individual trajectories by seed.

For the original fixture only, treat the three previously failed velocity
components at step 100 as the targeted endpoints. For each difference in
engine means, compute its unpaired standard error from the two seed sample
variances, then form a symmetric interval using the fixed multiplier `2.15`.
With 512 samples per engine, the Welch degrees of freedom are at least 511;
this multiplier is conservative for a two-sided 96.67% Student interval,
corresponding to one-sided alpha 0.05/3 for the three endpoints under the
usual independence, variance and distributional approximations. Record the
means, standard errors and interval. The targeted check passes only when all
three intervals lie strictly inside `(-0.02, 0.02) nm/ps`. The margin is the
original investigation bound, not an approved production equivalence margin.
Failure to fit the interval is inconclusive about equivalence, not proof of a
physical difference. Passing is limited to these selected endpoints, fixture,
time and settings; it does not establish equivalence of the full dynamics.

For both fixtures, also report the original point-estimate comparisons at all
three sampled steps: box `5e-5 nm`, positions `0.002 nm`, velocities
`0.02 nm/ps`, force `0.05 kJ/mol/nm`, kinetic energy `1.5 kJ/mol`, and each
pressure component `0.75 bar`. Resolve positions against the fixture's
initial image and reject ambiguous displacements. The slanted fixture's
128-seed results are exploratory point estimates, with descriptive standard
errors, not a powered equivalence test. For the original fixture, report the
eight consecutive 64-label block results as descriptive variability only;
they are not independent confirmations and must not replace the full-sample
check. Preserve failures and partial execution records. Do not adjust bounds,
seed counts, endpoints or methods after observing data.

These short four-atom ensembles are not production acceptance, long-time
sampling, membrane, study-system or completed-application validation.
Reviewer selection remains deferred.
