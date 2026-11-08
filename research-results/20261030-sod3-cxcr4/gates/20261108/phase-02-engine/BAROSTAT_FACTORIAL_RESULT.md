# Constraint-feedback and coordinate-order experiment

**Result: both switches affected agreement on this fixture.** The existing
experimental order, with constraint-impulse feedback and scaling after the
projected drift, met the comparison limits at 1 and 2 fs. Each of the other
three combinations exceeded the position, cell and force limits at both
timesteps. This identifies useful differences to investigate; it is not a
validated repair of the legacy barostat.

The [protocol](BAROSTAT_FACTORIAL_PROTOCOL.md) specified four arms against
fresh trajectories from pinned double-precision GROMACS, using a previously
studied moving SETTLE water and Lennard-Jones probe. For the early-scale arm,
the provisional unscaled drift computes the same candidate impulse as the
late-scale arm, then a cloned state is restored and the actual scaled drift is
projected. This diagnostic construction isolates the switches at the initial
step; later effects can interact as the trajectories diverge. The
[record](barostat-factorial-reference.json) includes the observations,
component checks, input and executable hashes, and commands. Its top-level
`passed` means that the positive control met its limits, not that all arms did.

Maximum component errors over the eleven matching timestamps and both
timesteps were:

| Impulse feedback | Scale order | Position, nm | Cell, nm | Force, kJ/mol/nm |
| --- | --- | ---: | ---: | ---: |
| Off | Before drift/projection | `1.53e-5` | `1.46e-5` | `5.24e-5` |
| Off | After drift/projection | `7.52e-6` | `1.46e-5` | `6.17e-5` |
| On | Before drift/projection | `1.53e-5` | `1.47e-5` | `5.29e-5` |
| On | After drift/projection | `2.25e-9` | `4.36e-9` | `1.86e-8` |
| Comparison limit | | `1e-6` | `1e-6` | `1e-5` |

All velocity checks passed the `1e-4 nm/ps` limit. For the positive control,
all 528 checks per timestep passed, including absolute pressure within
`0.005 bar`; its worst pressure error was `1.49e-4 bar`. Pressure in the
other arms was retained as feedback but was not treated as the same validated
observable. There were 136/148 failed checks for feedback-off/early,
140/140 for feedback-off/late and 136/148 for feedback-on/early, at 1/2 fs
respectively, out of 429 checks per arm and timestep.

At the first step, switching the candidate impulse feedback changed the
pressure tensor by up to `0.00751 bar`; moving scaling across the drift and
projection changed coordinates by up to `6.12e-6 nm` at 1 fs and
`1.23e-5 nm` at 2 fs. Initial feedback and scales agreed between the two order
arms for each feedback setting within the diagnostic guard. The test also
checked the feedback difference against the declared impulse/volume formula.
Later feedback and trajectory effects are coupled; these observations do not
assign a unique cause to the earlier legacy mismatch.

The factorial switches exist only in a [temporary-source patch](barostat-factorial-experimental.patch).
The unmodified synchronized prototype independently reproduced the
positive-control output in a [post-hoc code-path check](barostat-factorial-positive-control.json)
against the same fixture; that check is not an independent engine validation.
The application source and its defaults were not patched.

The first [setup record](barostat-factorial-initial-setup.json) stopped when
an equality guard of `1e-10` encountered approximately `2.5e-10 bar` variation
between initial feedback values. The [original validator](barostat-factorial-initial-validator.py.txt)
is retained with its recorded hash. After inspection, the guard for pressure
and impulse equality was set to `1e-8` in their respective units, with a
`1e-12` scale guard. This was a diagnostic setup adjustment; the prospective
reference comparison limits and physical settings were unchanged. Raw
trajectories and build artifacts reside only in temporary locations.

This is a short, deterministic, reused synthetic system. It does not validate
the legacy barostat, long-time pressure coupling, CSVR sampling, POPC, WALP23,
study models or the completed application. Reviewer selection remains
deferred.
