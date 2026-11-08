#!/usr/bin/env python3
"""Post-hoc test of Ewald finite-index boundary symmetry."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from audit_ewald_axis_vectors import canonical
from audit_ewald_reciprocal_delta import vector_set
from validate_ewald_axis_permutations import BOX, FRAMES, analytic


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment',type=Path,required=True)
    parser.add_argument('--vector-audit',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    experiment=json.loads(args.experiment.read_text())
    audit=json.loads(args.vector_audit.read_text())
    if experiment['failure'] is not None or len(experiment['cases'])!=24 or audit['status']!='passed':
        raise ValueError('prior experiments incomplete')
    scripts=[Path(__file__).resolve(),Path(__file__).with_name('audit_ewald_axis_vectors.py'),
             Path(__file__).with_name('audit_ewald_reciprocal_delta.py'),
             Path(__file__).with_name('validate_ewald_axis_permutations.py'),
             Path(__file__).parent/'gates/20261108/phase-02-engine/EWALD_AXIS_BOUNDARY_FOLLOWUP.md']
    pins={str(path):sha(path) for path in [args.experiment,args.vector_audit,*scripts]}
    groups={}
    for case in experiment['cases']:
        perm=case['permutation']
        box,xyz=BOX[perm],(FRAMES[case['frame']]*BOX)[:,perm]
        for mode,arm in case['arms'].items():
            kmax=arm['kmax']
            full=vector_set(kmax,box)
            inner={v for v in full if all(abs(i)<kmax for i in v)}
            if not inner or not inner<full:
                raise ValueError('boundary control has no removed or remaining vectors')
            energy,force=analytic(xyz,box,case['reference']['alpha_per_angstrom'],np.asarray(sorted(inner),dtype=float))
            key=(case['frame'],case['accuracy'],mode)
            groups.setdefault(key,[]).append({'permutation':perm,'indices':canonical(inner,perm),
                'energy':energy,'force':force[:,np.argsort(perm)],'removed':len(full-inner)})
    output=[]
    for (frame,accuracy,mode),cases in groups.items():
        origin=cases[0]
        if origin['permutation']!=[0,1,2] or len(cases)!=6:
            raise ValueError('unexpected permutation ordering')
        set_error=max(len(c['indices'] ^ origin['indices']) for c in cases)
        energy_error=max(abs(c['energy']-origin['energy']) for c in cases)
        force_error=max(float(np.max(np.abs(c['force']-origin['force']))) for c in cases)
        output.append({'frame':frame,'accuracy':accuracy,'arm':mode,
                       'max_symmetric_index_set_difference':set_error,
                       'max_energy_difference_kj_mol':energy_error,
                       'max_force_difference_kj_mol_nm':force_error,
                       'removed_vector_range':[min(c['removed'] for c in cases),max(c['removed'] for c in cases)],
                       'passed':set_error==0 and energy_error<1e-8 and force_error<1e-7})
    if any(sha(Path(p))!=digest for p,digest in pins.items()):
        raise ValueError('input changed')
    result={'schema_version':1,'kind':'post-hoc-ewald-index-boundary-audit',
            'status':'passed' if all(c['passed'] for c in output) else 'failed',
            'input_sha256':pins,'cases':output,
            'limitations':'Boundary removal is an analytical symmetry control, not an accuracy correction or validated solver.'}
    with args.output.open('x') as file:
        json.dump(result,file,indent=2,allow_nan=False)
        file.write('\n')
    print(json.dumps({'status':result['status'],'cases':output},indent=2))
    if result['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
