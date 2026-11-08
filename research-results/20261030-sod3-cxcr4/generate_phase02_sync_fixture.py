#!/usr/bin/env python3
"""Generate the prospective synchronized-barostat fixture."""
import math

import numpy as np

o = np.array([1.20, 1.18, 1.22])
oh, hh = 0.09572, 0.1513900655
u, w = np.array([0.8, 0., 0.6]), np.array([-0.36, 0.8, 0.48])
cosine = (2 * oh**2 - hh**2) / (2 * oh**2)
r1, r2 = oh * u, oh * (cosine * u + math.sqrt(1 - cosine**2) * w)
omega, v = np.array([1.2, -0.7, 0.8]), np.array([0.023, -0.015, 0.011])
positions = [o, o + r1, o + r2, np.array([1.55, 1.26, 1.27])]
velocities = [v, v + np.cross(omega, r1), v + np.cross(omega, r2), np.array([-0.012, 0.009, 0.015])]
print("Prospective synchronized barostat diagnostic")
print("4")
for i, (p, velocity) in enumerate(zip(positions, velocities)):
    resnr, res = (1, "WAT") if i < 3 else (2, "SOL")
    name = ["O", "H1", "H2", "X"][i]
    print(f"{resnr:5d}{res:<5}{name:>5}{i+1:5d}" + "".join(f"{x:16.10f}" for x in p) + "".join(f"{x:16.10f}" for x in velocity))
print("   3.00000   3.00000   3.00000")
