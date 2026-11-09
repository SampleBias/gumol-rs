# Full POPC GPU molecular-pressure diagnostic

Use the previously source-validated full 32,512-atom POPC/water Amber input,
1 nm cutoff, order-6 PME at 0.05 nm target spacing and requested accuracy
1e-9. Run the experimental centroid-scaling pressure path on an actual CUDA
device with strict fallback rejection. Set hydrogen-bond and rigid three-site
water constraints, require the independently counted 20,736 constrained
degrees, and seed projected-temperature initialization at 303.15 K. Use one
0.1 fs diagnostic step, Berendsen thermostat relaxation 1000 fs, barostat
relaxation 2000 fs, compressibility 4.5e-5 bar^-1 and nominal 1 bar target.
Record the full coordinates, velocities, cell, saved-state pressure, scaling,
temperature and device counters. Require finite values, saved-constraint
geometry to pass the existing 1e-4 monitor, and two device evaluations with
no fallback. Use one CPU thread and a 300-second wall limit; CUDA virtual
address space is not capped, and peak VRAM is not measured. A failed run is
retained and is not reference evidence.

If that step succeeds, compare its pre-step molecular pressure against the
original GROMACS source topology in a separately recorded finite-strain
protocol. This is a single diagnostic step from an unrelaxed configuration,
not a validated pressure ensemble, equilibration, production timestep or
membrane observable. Bonded, virial, reciprocal PME and correction work
remain on CPU.
