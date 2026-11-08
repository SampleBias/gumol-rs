#!/usr/bin/env python3
"""Reconstruct recorded A/D/S/B impulses from full-step states."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from fullstep_pressure_reference import project_velocity,spec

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
        raise ValueError('reference or source differs')
    paths=[args.reference,source,Path(__file__).resolve(),GATE/'FULLSTEP_IMPULSE_RECONSTRUCTION_FOLLOWUP.md']
    pins={str(p):sha(p) for p in paths}
    results=[]
    for case in data['cases']:
        masses,bonds,_,force,rawv=spec(case['molecule'])
        mass=masses[:,None];h=case['timestep_fs']/1000
        for branch in ('mass_metric','openmm'):
            previous_q=None;previous_v=None
            for step in case['steps']:
                state=step[branch]
                qd=np.asarray(state['q_drift']);qp=np.asarray(state['q_projected']);qa=np.asarray(state['q_affine'])
                q=np.asarray(state['q']);va=np.asarray(state['v_after_first_projection']);v=np.asarray(state['v'])
                scale=np.asarray(state['scale'])
                if previous_q is None:
                    previous_q=qd-h*va
                    previous_v=project_velocity(previous_q,rawv,masses,bonds)
                predicted={'A':mass*(va-previous_v)-.5*h*force,
                           'D':mass*(qp-qd)/h,
                           'S':mass*(q-qa)/h}
                vbtrial=va+(qp-qd)/h+(q-qa)/h+.5*h*force/mass
                predicted['B']=mass*(v-vbtrial)
                impulse_error={key:float(np.max(np.abs(predicted[key]-np.asarray(state['impulses'][key])))) for key in ('A','D','S','B')}
                drift_error=float(np.max(np.abs(qd-(previous_q+h*va))))
                affine_error=float(np.max(np.abs(qa-qp*scale)))
                results.append({'molecule':case['molecule'],'cell':case['cell'],'timestep_fs':case['timestep_fs'],
                    'compressibility_per_bar':case['compressibility_per_bar'],'branch':branch,'step':step['step'],
                    'impulse_errors_dalton_nm_ps':impulse_error,'drift_error_nm':drift_error,'affine_error_nm':affine_error,
                    'passed':max(impulse_error.values())<1e-9 and drift_error<1e-12 and affine_error<1e-12})
                previous_q=q;previous_v=v
    if len(results)!=64 or any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('missing cases or changed input')
    report={'schema_version':1,'kind':'post-hoc-fullstep-impulse-reconstruction',
            'status':'passed' if all(c['passed'] for c in results) else 'failed','input_sha256':pins,'cases':results,
            'limitations':'Algebraic reconstruction of stored stages, not independent validation of the proposed pressure convention.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':report['status'],'cases':len(results),
          'max_impulse_error':max(max(c['impulse_errors_dalton_nm_ps'].values()) for c in results),
          'max_drift_error_nm':max(c['drift_error_nm'] for c in results),
          'max_affine_error_nm':max(c['affine_error_nm'] for c in results)},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
