# WALP23/POPC rigid-water GPU compatibility step

Only after the diagnostic checkpoint and its corrected 24,867-constraint
read-back pass, run one 0.1 fs experimental molecular-scaling step on the
actual GPU. Use the pinned combined topology and checkpoint, order-6 PME,
0.05 nm target spacing, requested accuracy 1e-9, 1 nm cutoff, projected
303.15 K initialization, 1 bar nominal target, the same diagnostic thermostat
and pressure time constants as the full POPC check, and the per-step
constraint monitor. Require finite pressures, cell, temperature and positions,
24,867 frozen degrees and exactly two successful GPU pair and real-space
Coulomb evaluations with no fallback. Use a 300-second wall limit and one CPU
thread; CUDA address space and peak VRAM are not capped/measured. Record
device, hashes, runtime and failures.

The checkpoint is not an equilibrated membrane; its earlier raw-force screens
failed. This single step is a compatibility diagnostic, not an independent
pressure reference, a trajectory validation, an accepted force field or a
production ensemble.
