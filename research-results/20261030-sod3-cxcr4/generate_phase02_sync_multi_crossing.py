#!/usr/bin/env python3
"""Generate two constrained dimers that cross different periodic axes."""
positions = [(2.995, 2.700, 1.500), (.055, 2.780, 1.500),
             (.340, 2.995, 1.500), (.400, .075, 1.500)]
velocities = [(.180, .010, .000), (.148, .034, .000),
              (.000, .180, .000), (-.032, .204, .000)]
print("Interacting boundary-crossing constrained dimers")
print("4")
for i, (p, v) in enumerate(zip(positions, velocities)):
    print(f"{i//2+1:5d}{'DIM':<5}{('C' if i%2==0 else 'H'):>5}{i+1:5d}"
          + "".join(f"{x:16.10f}" for x in p) + "".join(f"{x:16.10f}" for x in v))
print("   3.00000   3.00000   3.00000")
