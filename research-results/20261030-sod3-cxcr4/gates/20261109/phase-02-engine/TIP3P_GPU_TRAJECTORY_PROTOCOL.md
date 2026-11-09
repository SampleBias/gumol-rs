# Device-required TIP3P trajectory comparison

After the minimized fixture and CPU captures pass their integrity checks,
repeat the same 500-step 1 fs and 2 fs experimental trajectories on an
actual CUDA device. Keep the same seeded initial velocities, constraints,
PME, pressure and thermostat settings. Require strict device execution,
500 saved pre-step states plus the final endpoint, 342 monitored constraints,
and 1,001 successful pair and real-space Coulomb evaluations with no fallback
or errors. The count includes setup, 500 recorded force evaluations and 500
step evaluations. Compare every GPU state with the corresponding retained
CPU state: periodic positions within 1e-6 nm, velocities within 1e-4 nm/ps,
cell lengths within 1e-8 nm, temperature within 0.01 K, each pressure component
within `0.02 + 1e-5 |CPU|` bar, and each force component within
`1e-5 + 1e-7 |CPU|` kJ/mol/nm. Check the final endpoint and finite data.
Record first failing frames and all errors; do not equate GPU/CPU agreement
with independent force-field validation.

Pin inputs, executable, scripts, device and driver; use one CPU thread and a
300-second wall limit per case. CUDA virtual address space is not capped and
peak VRAM is not measured. These short nonequilibrated water trajectories do
not select production hardware, pressure/temperature ensembles or timestep.
