#!/usr/bin/env python3
"""Generate the prespecified periodic interacting-dimer cell conditions."""
import sys

BOXES = {'compact': (3.2, 3.6, 3.4), 'extended': (4.0, 3.4, 4.2)}
VELOCITIES = ((.28, .01, .015), (.24, .04, .015), (0., .22, -.012), (.024, .252, -.012))


def generate(name):
    x, y, z = BOXES[name]
    positions = ((x-.003,y-.28,.4*z), (.057,y-.20,.4*z), (.33,y-.003,.4*z+.04), (.25,.057,.4*z+.04))
    lines = ['Prospective multicell periodic interacting dimers: '+name, '4']
    for i, (p, v) in enumerate(zip(positions, VELOCITIES)):
        lines.append(f"{i//2+1:5d}{'DIM':<5}{('C' if i%2==0 else 'H'):>5}{i+1:5d}" + ''.join(f'{a:16.10f}' for a in (*p, *v)))
    lines.append(''.join(f'{a:12.5f}' for a in (x, y, z)))
    return '\n'.join(lines)+'\n'


if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in BOXES:
        raise SystemExit('expected compact or extended')
    print(generate(sys.argv[1]), end='')
