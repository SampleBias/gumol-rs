#!/usr/bin/env python3
"""Generate two 3D interacting dimer fixtures for the long pressure audit."""
import sys

CASES = {
    'slanted': {
        'box': (4.0,3.4,4.2),
        'positions': ((3.996,3.08,2.016),(.032,3.128,2.096),(.31,3.396,2.066),(.262,.060,2.126)),
        'velocities': ((.20,.014,.010),(.144,.008,.0388),(-.005,.21,-.015),(-.0284,.2022,-.0254)),
    },
    'tilted': {
        'box': (3.6,4.0,3.6),
        'positions': ((3.596,3.69,1.65),(.076,3.69,1.71),(.32,3.996,1.72),(.26,.076,1.72)),
        'velocities': ((.22,.004,-.012),(.202,.031,.012),(.003,.23,.008),(.019,.242,.006)),
    },
}


def generate(name):
    c=CASES[name]; lines=['Independent long dimer pressure audit: '+name,'4']
    for i,(p,v) in enumerate(zip(c['positions'],c['velocities'])):
        lines.append(f"{i//2+1:5d}{'DIM':<5}{('C' if i%2==0 else 'H'):>5}{i+1:5d}"+''.join(f'{x:16.10f}' for x in (*p,*v)))
    lines.append(''.join(f'{x:12.5f}' for x in c['box']))
    return '\n'.join(lines)+'\n'


if __name__=='__main__':
    if len(sys.argv)!=2 or sys.argv[1] not in CASES: raise SystemExit('expected slanted or tilted')
    print(generate(sys.argv[1]),end='')
