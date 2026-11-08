#!/usr/bin/env python3
"""Check physical-virial work and pressure reconstruction on recorded states."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from fullstep_pressure_reference import CONVERSION,TAU,TARGET,spec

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
    paths=[args.reference,source,Path(__file__).resolve(),GATE/'FULLSTEP_PHYSICAL_VIRIAL_FOLLOWUP.md']
    pins={str(p):sha(p) for p in paths}
    tests=[];eps=1e-6
    for case in data['cases']:
        masses,_,_,force,_=spec(case['molecule'])
        if np.max(np.abs(force.sum(axis=0)))>1e-12:
            raise ValueError('force is not balanced')
        h=case['timestep_fs']/1000
        for branch in ('mass_metric','openmm'):
            previous_pressure=None
            for step in case['steps']:
                state=step[branch];q=np.asarray(state['q']);box=np.asarray(state['box'])
                center=np.sum(masses[:,None]*q,axis=0)/masses.sum();lever=q-center
                physical=np.asarray(state['physical']);errors=[]
                for i in range(3):
                    for j in range(i,3):
                        strain=np.zeros((3,3));strain[i,j]=1;strain[j,i]=1
                        plus=q+eps*(lever@strain.T);minus=q-eps*(lever@strain.T)
                        uplus=-float(np.sum(plus*force));uminus=-float(np.sum(minus*force))
                        work=-(uplus-uminus)/(2*eps)
                        errors.append(abs(work-float(np.sum(physical*strain))))
                moments=sum(np.asarray(state['moments'][key]) for key in ('A','D','S','B'))
                reconstructed=(np.asarray(state['kinetic'])+physical+moments)/np.prod(box)*CONVERSION
                pressure_error=float(np.max(np.abs(reconstructed-np.asarray(state['pressure']))))
                if previous_pressure is None:
                    expected=np.ones(3)
                else:
                    diag=np.diag(previous_pressure);lat=(diag[0]+diag[1])/2
                    expected=1-case['compressibility_per_bar']*h/(3*TAU)*(TARGET-np.array([lat,lat,diag[2]]))
                scale_error=float(np.max(np.abs(expected-np.asarray(state['scale']))))
                work_error=max(errors)
                tests.append({'molecule':case['molecule'],'cell':case['cell'],'timestep_fs':case['timestep_fs'],
                    'compressibility_per_bar':case['compressibility_per_bar'],'branch':branch,'step':step['step'],
                    'max_finite_strain_error_kj_mol':work_error,'pressure_reconstruction_error_bar':pressure_error,
                    'scale_reconstruction_error':scale_error,
                    'passed':work_error<1e-8 and pressure_error<1e-9 and scale_error<1e-12})
                previous_pressure=np.asarray(state['pressure'])
    if len(tests)!=64 or any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('cases missing or input changed')
    report={'schema_version':1,'kind':'post-hoc-fullstep-physical-virial',
            'status':'passed' if all(x['passed'] for x in tests) else 'failed','input_sha256':pins,
            'cases':tests,'limitations':'Synthetic constant-force algebra only; not an independent physical validation of the pressure convention or ensemble.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':report['status'],'cases':len(tests),
        'max_work_error_kj_mol':max(x['max_finite_strain_error_kj_mol'] for x in tests),
        'max_pressure_error_bar':max(x['pressure_reconstruction_error_bar'] for x in tests),
        'max_scale_error':max(x['scale_reconstruction_error'] for x in tests)},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
