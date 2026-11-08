#!/usr/bin/env python3
"""Generate the prescribed constrained dimer and LJ particle fixture."""
import numpy as np

c = np.array([1.20, 1.18, 1.22])
r = np.array([0.06, 0.08, 0.0])
omega = np.array([1.2, -0.7, 0.8])
v = np.array([0.023, -0.015, 0.011])
positions = [c, c + r, np.array([1.55, 1.26, 1.27])]
velocities = [v, v + np.cross(omega, r), np.array([-0.012, 0.009, 0.015])]
print("Prospective constrained dimer and LJ particle")
print("3")
for i, (p, velocity) in enumerate(zip(positions, velocities)):
    resnr, res = (1, "DIM") if i < 2 else (2, "SOL")
    name = ["C", "H", "X"][i]
    print(f"{resnr:5d}{res:<5}{name:>5}{i+1:5d}" + "".join(f"{x:16.10f}" for x in p) + "".join(f"{x:16.10f}" for x in velocity))
print("   3.00000   3.00000   3.00000")
