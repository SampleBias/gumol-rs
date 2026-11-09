# Molecular candidate drift-projection follow-up

The 1,000-step molecular-barostat comparison failed all four trajectory
cases even though saved bonds remained within the stated bound. Preserve that
failure. Investigate position projection at matched inputs before changing
the candidate or drawing a pressure conclusion.

Rerun the unchanged Gumol candidate and use its saved states at steps 0, 1,
10, 100, 500 and 999 in the two cells at 1 and 2 fs. Recover the preceding
unscaled Gumol projected positions from each next saved frame by inverting
the recorded group-centroid scale. From each identical saved position,
velocity and force, independently form the half-kick and drift. Apply OpenMM
Reference `Context.applyConstraints` to that drift and also run an OpenMM
`CustomIntegrator` that applies the kick, drift and its integrated position
constraint operation with the usual position correction. Compare both
projected positions to the recovered Gumol projection and to one another,
using 1e-9 nm per-coordinate bounds, periodic image alignment, the same
0.109 nm target and tolerance 1e-12. Check the inverse scaling by applying it
again and recovering the stored frame within 1e-12 nm. Record all per-stage
errors and bond residuals. Do not assume either reference has the same
constraint algorithm merely because distances agree.

This is a stage-level diagnostic, not a new trajectory comparison or proof
of correct pressure coupling. Do not overwrite the failed trajectory result
or modify its validator, inputs or candidate source before this follow-up.
