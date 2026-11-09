# Branched constraint reference ordering probe

The original coupled-pressure trajectory and the matched-stage follow-up
reported large OpenMM Reference errors for the branched case with masses
`(12,1,14,16)` Da. This probe varies only constraint insertion order and
OpenMM platform. Preserve the earlier reports and source hashes. On the same
rounded-target geometry and same first-velocity and drift-position stage
inputs used by the follow-up, evaluate all six permutations of the three
bonds on each locally available `Reference` and `CPU` platform. Use 1e-12
OpenMM constraint tolerance. Record missing platforms explicitly rather than
counting them as passes. Compare each outcome to the unchanged dense result,
record finite status, maximum difference, constraint residual, and net mass
shift or impulse, and apply the previous follow-up stage thresholds.

Classify this as a diagnostic, not a pressure validation or a demonstration
that one solver or insertion order is correct for all systems. Different
projection algorithms can satisfy constraints with different position
corrections. Avoid inferring the implementation cause solely from this probe.
