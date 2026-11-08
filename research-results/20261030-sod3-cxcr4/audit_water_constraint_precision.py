#!/usr/bin/env python3
"""Diagnose an OpenMM water constraint-length precision fingerprint."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit
from fullstep_pressure_reference import OpenMMProjector, project_positions, spec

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
        raise FileExistsError('report exists')
    original=json.loads(args.reference.read_text())
    source=ROOT/'research-results/20261030-sod3-cxcr4/fullstep_pressure_reference.py'
    if original['failure'] is not None or original['status']!='failed' or len(original['cases'])!=16 or original['input_sha256'].get(str(source.resolve()))!=sha(source):
        raise ValueError('original reference or source differs')
    paths=[args.reference,source,Path(__file__).resolve(),GATE/'WATER_CONSTRAINT_PRECISION_FOLLOWUP.md']
    pins={str(p):sha(p) for p in paths}
    masses,bonds,template,_,_=spec('water')
    target=np.array([x[2] for x in bonds])
    rounded=np.asarray(target,dtype=np.float32).astype(float)
    observations=[]
    for case in original['cases']:
        if case['molecule']!='water':
            continue
        for step in case['steps']:
            q=np.asarray(step['openmm']['q'])
            distances=np.array([np.linalg.norm(q[i]-q[j]) for i,j,_ in bonds])
            observations.append({'cell':case['cell'],'timestep_fs':case['timestep_fs'],
                'compressibility_per_bar':case['compressibility_per_bar'],'step':step['step'],
                'distances_nm':distances.tolist(),'max_error_vs_requested_nm':float(np.max(np.abs(distances-target))),
                'max_error_vs_binary32_nm':float(np.max(np.abs(distances-rounded))),
                'passed':bool(np.max(np.abs(distances-rounded))<1e-12)})
    projector=OpenMMProjector(masses,bonds,.001)
    api=np.array([projector.system.getConstraintParameters(i)[2].value_in_unit(unit.nanometer) for i in range(3)])
    requested=project_positions(template,masses,bonds,template)
    q=projector.positions(requested)
    probe=np.array([np.linalg.norm(q[i]-q[j]) for i,j,_ in bonds])
    if len(observations)!=16 or np.max(np.abs(api-target))>1e-15:
        raise ValueError('unexpected System constraint parameters')
    if any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('input changed')
    report={'schema_version':1,'kind':'post-hoc-openmm-water-constraint-precision',
            'status':'passed' if all(v['passed'] for v in observations) and np.max(np.abs(probe-rounded))<1e-12 else 'failed',
            'input_sha256':pins,'requested_nm':target.tolist(),'binary32_rounded_nm':rounded.tolist(),
            'system_api_parameters_nm':api.tolist(),'probe_distances_nm':probe.tolist(),
            'max_recorded_error_vs_binary32_nm':max(v['max_error_vs_binary32_nm'] for v in observations),
            'cases':observations,
            'limitations':'Post-hoc numerical fingerprint, not proof of internal implementation or validation of the pressure convention. Original failed limits remain unchanged.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('cases','input_sha256')},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
