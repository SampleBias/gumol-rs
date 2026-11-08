#!/usr/bin/env python3
"""Generate the prospectively specified held-out moving SETTLE/LJ fixture."""
import math

import numpy as np

oxygen = np.array([1.10, 1.20, 1.25])
oh = 0.09572
hh = 0.1513900655
u = np.array([0.6, 0.8, 0.0])
w = np.array([-0.48, 0.36, 0.8])
cosine = (2 * oh**2 - hh**2) / (2 * oh**2)
r1 = oh * u
r2 = oh * (cosine * u + math.sqrt(1 - cosine**2) * w)
omega = np.array([0.7, -1.1, 0.4])
velocity = np.array([0.035, -0.025, 0.018])
positions = [oxygen, oxygen + r1, oxygen + r2, np.array([1.49, 1.22, 1.28])]
velocities = [velocity, velocity + np.cross(omega, r1), velocity + np.cross(omega, r2), np.array([-0.01, 0.02, -0.005])]
names = ["O", "H1", "H2", "X"]
print("Held-out moving water and LJ particle; diagnostic only")
print("4")
for i, (p, v) in enumerate(zip(positions, velocities)):
    resnr, res = (1, "WAT") if i < 3 else (2, "SOL")
    print(f"{resnr:5d}{res:<5}{names[i]:>5}{i+1:5d}" + "".join(f"{x:16.10f}" for x in p) + "".join(f"{x:16.10f}" for x in v))
print("   3.00000   3.00000   3.00000")
