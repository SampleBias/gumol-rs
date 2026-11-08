# Legacy semi-isotropic start-of-step scale experiment

**Result: the candidate improved the tested trajectories but failed the
declared limits at both timesteps.** It is not a validated barostat correction.
The [protocol](LEGACY_START_SCALE_PROTOCOL.md) specifies fresh matched-time
comparisons against pinned double-precision GROMACS, using a reused moving
SETTLE water and a Lennard-Jones probe, for ten steps at 1 and 2 fs. The
[complete record](legacy-start-scale-reference.json) includes both controls,
all component checks, pressure diagnostics, commands, hashes and settings.

The candidate changes a temporary copy of the legacy semi-isotropic
integrator: it computes a scale from the current saved state's uncorrected
stress before applying the step, instead of applying the scale left from the
preceding step. The [patch](legacy-start-scale-experimental.patch) is not
applied to the application. The unchanged integrator is the control. Both
still omit constraint virial from feedback and use legacy coordinate ordering.

The following are the worst absolute component differences over matching
timestamps and both timesteps. Limits were specified before either numerical
comparison. Velocities below use the observation-phase conversion described
later; pressure is excluded because its recorded values are not equivalent.

| Observable | Control maximum | Candidate maximum | Limit |
| --- | ---: | ---: | ---: |
| Position, nm | `2.40e-4` | `1.51e-5` | `1e-6` |
| Box length, nm | `4.63e-4` | `1.35e-5` | `1e-6` |
| Force, kJ/mol/nm | `2.22e-3` | `2.60e-4` | `1e-5` |
| Velocity, nm/ps | `3.11e-6` | `1.39e-5` | `1e-4` |

At 1 fs, 138 of the candidate's 429 component checks failed; at 2 fs,
187 of 429 failed. The control failed 210 checks at each timestep. Both
candidate trajectories exceeded the position, box and force limits; all
velocity checks passed. The candidate's first applied cell scale closely
matched the first reference box ratio, while the control's first scale was
exactly one. Nonzero force, motion, cell scaling and constraint impulses were
checked. These results support investigating step timing, but do not identify
the remaining discrepancy's unique cause or establish a pressure convention.

## Setup and reproducibility

The first build check detected identical candidate and control binaries: a
shared Cargo target directory had reused local artifacts. The numerical
experiment did not run. Both variants were then rebuilt with `gumol-sim`
explicitly recompiled from their respective source trees, and the final
binaries had different recorded hashes. For future reproductions, use distinct
target directories or otherwise verify that both crate builds are fresh. The
validator checks the exact candidate source against the published patch and
rejects identical executables.

The [initial setup](legacy-start-scale-initial-setup.json) stopped before
numerical comparisons because its fixture check incorrectly assumed that the
reference's initial saved velocity equaled its raw input velocity. The
[velocity-phase addendum](LEGACY_START_SCALE_VELOCITY_ADDENDUM.md), written
after inspecting that initial output, describes the diagnostic half-kick and
projection on a clone of each Gumol saved state. The raw legacy velocities are
also retained. The [original validator](legacy-start-scale-initial-validator.py.txt)
and [example](legacy-start-scale-initial-example.rs.txt) are preserved and
match the initial setup's source hashes. The physical settings and numerical
limits were not changed; the phase conversion was clarified after that setup,
so it was not independently preregistered. Raw GROMACS files and build logs
are temporary and can be removed by the environment.

This short deterministic, reused synthetic test does not validate the
existing barostats, stochastic sampling, POPC, WALP23, the study models or the
completed application. The earlier failed 2 fs CSVR ensemble comparison also
remains open. Reviewer selection remains deferred.
