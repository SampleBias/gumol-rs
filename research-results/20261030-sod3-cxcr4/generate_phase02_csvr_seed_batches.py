#!/usr/bin/env python3
"""Prespecified domain-separated seed batches and fixed CSVR fixture."""
import hashlib

NONCE='gumol-csvr-seed-audit-20261108-v1'
COUNT=1024


def seed_batches():
    batches={'gumol':{},'gromacs':{}};seen=set()
    for engine in ('gumol','gromacs'):
        for batch in range(4):
            seeds=[]
            for index in range(COUNT):
                retry=0
                while True:
                    data=f'{NONCE}:{engine}:{batch}:{index}:{retry}'.encode('ascii')
                    seed=1_000_000+int.from_bytes(hashlib.sha256(data).digest()[:8],'big')%(2_147_483_647-1_000_000)
                    if seed not in seen:break
                    retry+=1
                seeds.append(seed);seen.add(seed)
            batches[engine][f'hash_{batch+1}']=seeds
    batches['gumol']['historical_512']=list(range(10001,10513))
    batches['gumol']['historical_2048']=list(range(50001,52049))
    batches['gromacs']['historical_512']=list(range(20001,20513))
    batches['gromacs']['historical_2048']=list(range(60001,62049))
    flattened=[s for groups in batches.values() for values in groups.values() for s in values]
    if len(flattened)!=len(set(flattened)) or min(flattened)<1 or max(flattened)>=2_147_483_647:
        raise ValueError('invalid or duplicated seed labels')
    return batches


def fixture():
    positions=((.5,.5,.5),(.6,.5,.5),(1.5,1.5,1.5),(1.5,1.6,1.5))
    velocities=((.18,.01,0.),(.18,.01,0.),(0.,.18,0.),(0.,.18,0.))
    lines=['Force-free translational constrained dimers','4']
    for i,(p,v) in enumerate(zip(positions,velocities)):
        lines.append(f"{i//2+1:5d}{'DIM':<5}{('C' if i%2==0 else 'H'):>5}{i+1:5d}"+''.join(f'{x:16.10f}' for x in (*p,*v)))
    lines.append('   3.00000   3.00000   3.00000')
    return '\n'.join(lines)+'\n'
