#!/usr/bin/env python3
"""Audit retained full-step intermediate states and virial cancellation."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('output exists')
    data=json.loads(args.reference.read_text())
    source=ROOT/'research-results/20261030-sod3-cxcr4/fullstep_pressure_reference.py'
    if data['failure'] is not None or len(data['cases'])!=16 or data['input_sha256'].get(str(source.resolve()))!=sha(source):
        raise ValueError('reference or original source differs')
    paths=[args.reference,source,Path(__file__).resolve(),GATE/'FULLSTEP_STAGE_ALIGNMENT_FOLLOWUP.md']
    pins={str(p):sha(p) for p in paths}
    output=[]
    for case in data['cases']:
        for step in case['steps']:
            a,b=step['mass_metric'],step['openmm']
            position={k:float(np.max(np.abs(np.asarray(a[k])-np.asarray(b[k])))) for k in ('q_drift','q_projected','q_affine','q')}
            velocity={k:float(np.max(np.abs(np.asarray(a[k])-np.asarray(b[k])))) for k in ('v_after_first_projection','v')}
            differences=[np.asarray(a['moments'][k])-np.asarray(b['moments'][k]) for k in ('A','D','S','B')]
            moments={name:float(np.max(np.abs(delta))) for name,delta in zip(('A','D','S','B'),differences)}
            output.append({'molecule':case['molecule'],'cell':case['cell'],'timestep_fs':case['timestep_fs'],
                'compressibility_per_bar':case['compressibility_per_bar'],'step':step['step'],
                'position_errors_nm':position,'velocity_errors_nm_ps':velocity,
                'stage_moment_errors_kj_mol':moments,'combined_moment_error_kj_mol':float(np.max(np.abs(sum(differences)))),
                'passed':max(position.values())<1e-9 and max(velocity.values())<1e-7})
    if len(output)!=32 or any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('missing cases or changed inputs')
    report={'schema_version':1,'kind':'post-hoc-fullstep-stage-alignment',
            'status':'passed' if all(x['passed'] for x in output) else 'failed','input_sha256':pins,
            'cases':output,'limitations':'Intermediate positions/velocities and moment differences only; this does not revise the failed water bond criterion or validate pressure.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':report['status'],'cases':len(output),
        'max_stage_position_error_nm':max(max(x['position_errors_nm'].values()) for x in output),
        'max_stage_velocity_error_nm_ps':max(max(x['velocity_errors_nm_ps'].values()) for x in output),
        'max_stage_moment_error_kj_mol':max(max(x['stage_moment_errors_kj_mol'].values()) for x in output),
        'max_combined_moment_error_kj_mol':max(x['combined_moment_error_kj_mol'] for x in output)},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
