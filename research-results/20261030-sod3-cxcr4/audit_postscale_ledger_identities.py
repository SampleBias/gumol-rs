#!/usr/bin/env python3
"""Check momentum, torque and virtual work for the proposed dimer ledger."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from evaluate_postscale_convention import BOX, STEP, PRESSURE_CONVERSION, closed_projection, initial, ledger


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--identities',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    previous=json.loads(args.identities.read_text())
    if previous['status']!='passed' or len(previous['cases'])!=12:
        raise ValueError('initial dimer evidence incomplete')
    source=Path(__file__).with_name('evaluate_postscale_convention.py')
    if previous['input_sha256'].get(str(source.resolve()))!=sha(source):
        raise ValueError('dimer evaluator differs from original pin')
    protocol=Path(__file__).parent/'gates/20261108/phase-02-engine/POSTSCALE_LEDGER_IDENTITY_PROTOCOL.md'
    inputs={str(p):sha(p) for p in (args.identities,Path(__file__).resolve(),source,protocol)}
    strain=np.array([[.31,-.12,.05],[-.12,-.21,.08],[.05,.08,.17]])
    epsilon=1e-6
    results=[]
    for case in previous['cases']:
        masses=np.asarray(case['masses_dalton'])
        scale=np.asarray(case['scale'])
        q,v=initial(masses,case['direction'])
        affine=q*scale
        final,velocity,vstar=closed_projection(affine,v,masses,STEP)
        jpos,jvel,pressure=ledger(affine,final,v,velocity,vstar,masses,STEP,BOX*scale)
        center=np.sum(masses[:,None]*final,axis=0)/np.sum(masses)
        lever=final-center
        linear=max(float(np.max(np.abs(np.sum(jpos,axis=0)))),float(np.max(np.abs(np.sum(jvel,axis=0)))))
        angular=max(float(np.max(np.abs(np.sum(np.cross(lever,jpos),axis=0)))),
                    float(np.max(np.abs(np.sum(np.cross(lever,jvel),axis=0)))))
        plus=final+epsilon*(lever@strain.T)
        minus=final-epsilon*(lever@strain.T)
        work=float(np.sum((jpos+jvel)*(plus-minus))/(2*epsilon*STEP))
        moment_work=float(np.sum(pressure*strain)*np.prod(BOX*scale)/PRESSURE_CONVERSION)
        error=abs(work-moment_work)
        results.append({'masses_dalton':masses.tolist(),'direction':case['direction'],'scale':scale.tolist(),
            'linear_impulse_residual_dalton_nm_ps':linear,'angular_impulse_residual_dalton_nm2_ps':angular,
            'virtual_work_error_kj_mol':error,'position_impulse_max':float(np.max(np.abs(jpos))),
            'velocity_impulse_max':float(np.max(np.abs(jvel))),
            'passed':linear<1e-9 and angular<1e-9 and error<1e-8})
    sensitive=any(c['position_impulse_max']>1e-8 and c['velocity_impulse_max']>1e-8 for c in results)
    if any(sha(Path(p))!=digest for p,digest in inputs.items()):
        raise ValueError('input changed')
    report={'schema_version':1,'kind':'post-hoc-postscale-ledger-identities',
            'status':'passed' if sensitive and all(c['passed'] for c in results) else 'failed',
            'input_sha256':inputs,'nontrivial_corrections_observed':sensitive,'cases':results,
            'limitations':'Isolated two-particle post-scaling stage; these algebraic identities do not validate the full pressure estimator, timestep integration, or an NPT ensemble.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False)
        file.write('\n')
    print(json.dumps({'status':report['status'],'cases':len(results),'sensitivity':sensitive,
                      'max_linear_impulse':max(c['linear_impulse_residual_dalton_nm_ps'] for c in results),
                      'max_angular_impulse':max(c['angular_impulse_residual_dalton_nm2_ps'] for c in results),
                      'max_virtual_work_error':max(c['virtual_work_error_kj_mol'] for c in results)},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
