# Every-step follow-up for the boundary-crossing dimers

The initial [five-step-sampled comparison](sync-multi-crossing-initial.json)
passed. Repeat the same fixture, timesteps, 100 integration steps, pressure
settings, reference version and numerical limits from the original
[protocol](SYNC_MULTI_CROSSING_PROTOCOL.md), but record and compare reference
coordinates, velocities, forces, cell and pressure at every step. Keep the
initial result and its [validator](sync-multi-crossing-initial-validator.py.txt).

Determine each heavy atom's boundary crossing from every-step fractional
coordinates in both engines. Reject a fractional nearest-image displacement
of 0.1 cell lengths or more per recorded step, or an observed per-step
velocity displacement estimate of 0.1 cell lengths or more. These are
sensitivity/alias checks for this fixture; sampled positions and velocities
still cannot prove that no unobserved excursion occurred between frames.
Preserve all failed checks and do not reinterpret an initial pass as broader
scientific validation. The only allowed reference warnings remain the two
specified in the original protocol.
