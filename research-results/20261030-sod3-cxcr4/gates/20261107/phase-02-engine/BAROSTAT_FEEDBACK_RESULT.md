# Experimental constrained-pressure feedback: held-out result

**Result: failed; candidate withdrawn.** The [predeclared protocol](BAROSTAT_EXPERIMENTAL_FEEDBACK_PROTOCOL.md)
tested the post-hoc dimer hypothesis on a separate force-free, three-site water
with semi-isotropic scaling, at 1 and 2 fs. The full
[result](barostat-feedback-candidate-initial.json) includes matched-time data,
source and executable hashes, versions and all checks. Exact candidate source
and runner snapshots are retained as `barostat-feedback-candidate-*.txt` for
reproduction in an isolated checkout; they are not active application code.
Each GROMACS preprocessing run issued the Berendsen ensemble warning, allowed
only for this diagnostic comparison.

The `1e-5 Å` position limit was exceeded in 18 component checks at each
timestep. Maximum position errors were `0.00018889 Å` at 1 fs and
`0.00037778 Å` at 2 fs. Maximum box errors were `4.15e-8 Å` and `8.33e-8 Å`,
and maximum pressure-component errors were `0.0005821 bar` and `0.0005858 bar`,
inside their respective bounds. Passing individual metrics does not make the
candidate pass the combined test.

At the first saved frame, the GROMACS O–H separations are 0.9998 and 0.9996 Å
for the two timesteps, versus 1 Å in the projected Gumol frame. The raw
trajectory was also inspected with `gmx dump`; this observation is consistent
with a difference in output/projection phase, but it does not establish the
reference engine's internal sequence or invalidate its constraint solver.
The original matched-time failure is retained rather than changing thresholds
or silently shifting frames. Determine the reference output phase and compare
equivalent projection states before proposing another pressure-feedback rule.
Neither this result nor the candidate validates a membrane or study system.
