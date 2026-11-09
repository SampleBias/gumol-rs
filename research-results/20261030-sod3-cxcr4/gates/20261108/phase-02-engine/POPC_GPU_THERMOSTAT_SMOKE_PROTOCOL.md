# Bounded POPC GPU thermostat/pressure compatibility check

On the previously tested 8,273-atom cropped POPC/water seed 13061, run ten
0.1 fs steps using the experimental molecular-scaling pressure candidate,
the saved-constraint monitor and reference-bounded Berendsen thermostat.
Use 303.15 K initial Boltzmann velocities (seed 20261108), a 1 ps thermostat
time, 1 bar lateral and normal pressure, 2 ps pressure-coupling time and
4.5e-5 bar^-1 compressibility. Set temperature degrees of freedom explicitly
to `3N - 6505`, confirm that setup actually found 6,505 constrained degrees,
and use the same 10 Å cutoff and order-6, 0.5 Å, 1e-9 requested-accuracy PME
settings as the static reference. Enable the neighbor list.

Require finite temperature, pressure, cell, scales and positions at every
step; positive cell lengths and scales; all saved constraint checks; and
exactly 11 successful device pair and Coulomb evaluations (setup plus ten
steps), without fallback or error. Measure elapsed time and process peak RSS,
limit wall time to 180 s, retain source/input/binary hashes, and record any
failure. No address-space limit is applied because CUDA initialization needs
large virtual mappings; this is not a measured VRAM limit.

The starting geometry is cropped and not an equilibrated membrane; the
simulation lasts only 1 fs. Berendsen coupling is diagnostic and does not
sample a correct NPT ensemble. This smoke check does not establish pressure
accuracy throughout a trajectory, stability at production timesteps,
thermostat distributions, membrane observables, WALP23, production settings
or a compute budget for the required physical benchmark.
