# GPU compatibility of the corrected cropped POPC fixture

After the corrected preparation and its serialized-constraint read-back pass,
run the existing device-required projected-temperature POPC diagnostic on the
new fixture. Keep its 1 nm cutoff, order-6 PME at 0.05 nm target spacing and
requested accuracy 1e-9, 303.15 K projected initialization, 0.1 fs timestep,
diagnostic Berendsen thermostat and molecular-scaling barostat. Require ten
completed steps with finite temperatures, pressures, scales and cells, all
6,505 constraints monitored, and 11 successful pair and Coulomb GPU
evaluations with no fallback. Pin the fixture and executable, use a
180-second wall limit and one CPU thread, and record host RSS, device and
failures. CUDA address space is not capped and peak VRAM is not measured.

This is one femtosecond of a cropped, unrelaxed engineering fixture. It does
not establish longer trajectories, physical membrane properties, an NPT
ensemble, production timestep or throughput.
