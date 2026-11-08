#!/usr/bin/env python3
"""Post-hoc fixed-alpha convergence of the held-out symmetric k-vector sum."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from validate_ewald_axis_permutations import reciprocal_half_indices,within
from validate_symmetric_ewald_heldout import CELLS,FRAMES,independent_sum


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def closed_sphere(kmax,box):
    indices=reciprocal_half_indices(kmax)
    k=indices*(2*math.pi/box)
    cutoff2=1.0001*(max(2*math.pi/box)*kmax)**2
    return indices[np.sum(k*k,axis=1)<=cutoff2]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    original=json.loads(args.experiment.read_text())
    if original['failure'] is not None or len(original['cases'])!=48 or not original['reference_passed']:
        raise ValueError('held-out experiment incomplete')
    base=Path(__file__).resolve().parent
    paths=[args.experiment,Path(__file__).resolve(),base/'validate_ewald_axis_permutations.py',
           base/'validate_symmetric_ewald_heldout.py',base/'gates/20261108/phase-02-engine/SYMMETRIC_EWALD_CONVERGENCE_FOLLOWUP.md']
    pins={str(p):sha(p) for p in paths}
    output=[]
    for case in original['cases']:
        if case['accuracy']!=1e-5 or case['permutation']!=[0,1,2]:
            continue
        cell=CELLS[case['cell']];xyz=FRAMES[case['frame']]*cell
        arm=case['arms']['symmetric-candidate'];k0=arm['kmax'];alpha=arm['alpha_per_angstrom']
        levels=[]
        for kmax in (k0,math.ceil(1.5*k0),2*k0,3*k0):
            indices=closed_sphere(kmax,cell)
            energy,force=independent_sum(xyz,cell,alpha,indices)
            comparison=within(energy,force,case['reference']['energy_kj_mol'],np.asarray(case['reference']['forces_kj_mol_nm']))
            levels.append({'kmax':kmax,'vector_count':len(indices),'energy_kj_mol':energy,
                           'forces_kj_mol_nm':force.tolist(),'vs_converged':comparison})
        baseline=levels[0]
        eerr=abs(baseline['energy_kj_mol']-arm['energy_kj_mol'])
        ferr=float(np.max(np.abs(np.asarray(baseline['forces_kj_mol_nm'])-np.asarray(arm['forces_kj_mol_nm']))))
        reproduced=eerr<1e-8 and ferr<1e-7
        converged=levels[-1]['vs_converged']['energy_passed'] and levels[-1]['vs_converged']['force_passed']
        output.append({'cell':case['cell'],'frame':case['frame'],'alpha_per_angstrom':alpha,'levels':levels,
                       'original_energy_residual':eerr,'original_force_residual':ferr,
                       'original_reproduced':reproduced,'last_level_passed':converged})
    if len(output)!=4 or any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('missing cases or changed input')
    report={'schema_version':1,'kind':'post-hoc-symmetric-ewald-convergence',
            'status':'passed' if all(c['original_reproduced'] and c['last_level_passed'] for c in output) else 'failed',
            'input_sha256':pins,'cases':output,
            'limitations':'Post-hoc fixed-alpha numerical check of four configurations; not an engine change, a general error estimate, or a revised candidate result.'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':report['status'],'cases':[{'cell':c['cell'],'frame':c['frame'],
          'kmax':[x['kmax'] for x in c['levels']],'force_errors':[x['vs_converged']['max_force_error_kj_mol_nm'] for x in c['levels']],
          'original_reproduced':c['original_reproduced'],'last_level_passed':c['last_level_passed']} for c in output]},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
