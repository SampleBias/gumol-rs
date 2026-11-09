# Device-required finer-PME TIP3P trajectory comparison

Repeat the previous device-required 500-step GPU/CPU comparisons on the same
minimized fixture, at both 1 fs and 2 fs, with the failure-driven 0.02 nm
target PME spacing. Keep the same explicit 342-atom diagnostic GPU threshold,
FP64 kernels, strict fallback rejection, cutoff, order, requested accuracy,
constraints, thermostat, barostat, per-frame CPU/GPU limits and resource
bounds. Compare all 500 pre-step states and the final endpoint and require
1,001 completed device evaluations of both pair and real-space Coulomb
kernels. Pin the finer CPU captures and preserve all earlier failures.

This is a numerical device/CPU comparison on related unequilibrated water
trajectories. It does not erase the independent-reference replay failures or
select a production GPU configuration, timestep or ensemble.
