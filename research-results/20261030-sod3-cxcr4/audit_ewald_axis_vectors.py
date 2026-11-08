#!/usr/bin/env python3
"""Reconstruct finite Ewald vector sets for the axis-permutation experiment."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from audit_ewald_reciprocal_delta import vector_set
from validate_ewald_axis_permutations import BOX, FRAMES, analytic


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical(vectors, permutation):
    inverse = np.argsort(permutation)
    result = set()
    for vector in vectors:
        item = tuple(int(x) for x in np.asarray(vector)[inverse])
        if next(x for x in item if x != 0) < 0:
            item = tuple(-x for x in item)
        result.add(item)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    data = json.loads(args.experiment.read_text())
    if data['failure'] is not None or len(data['cases']) != 24 or not data['reference_checks_passed']:
        raise ValueError('axis experiment incomplete')
    scripts = [Path(__file__).resolve(), Path(__file__).with_name('audit_ewald_reciprocal_delta.py'),
               Path(__file__).with_name('validate_ewald_axis_permutations.py'),
               Path(__file__).parent/'gates/20261108/phase-02-engine/EWALD_AXIS_VECTOR_FOLLOWUP.md']
    inputs = {str(path):sha(path) for path in [args.experiment,*scripts]}
    values, identities = [], {}
    for case in data['cases']:
        perm = case['permutation']
        box, xyz = BOX[perm], (FRAMES[case['frame']]*BOX)[:,perm]
        for mode, arm in case['arms'].items():
            vectors = vector_set(arm['kmax'], box)
            energy, force = analytic(xyz,box,case['reference']['alpha_per_angstrom'],np.asarray(sorted(vectors),dtype=float))
            eerr = abs(energy-arm['energy_kj_mol'])
            ferr = float(np.max(np.abs(force-np.asarray(arm['forces_kj_mol_nm']))))
            key = (case['frame'], case['accuracy'], mode)
            selected = canonical(vectors,perm)
            if perm == [0,1,2]:
                identities[key] = selected
            if key not in identities:
                raise ValueError('identity orientation must appear first')
            values.append({'frame':case['frame'],'accuracy':case['accuracy'],'permutation':perm,'arm':mode,
                'vector_count':len(selected),'axis_set_symmetric_difference':len(selected ^ identities[key]),
                'energy_residual_kj_mol':eerr,'max_force_residual_kj_mol_nm':ferr,
                'passed':eerr<1e-8 and ferr<1e-7})
    for path,digest in inputs.items():
        if sha(Path(path)) != digest:
            raise ValueError('inputs changed during audit')
    report = {'schema_version':1,'kind':'post-hoc-axis-vector-audit',
              'status':'passed' if all(x['passed'] for x in values) else 'failed',
              'input_sha256':inputs,'cases':values,
              'limitations':'Post-hoc reconstruction of the tested finite sums; it does not establish convergence or production correctness.'}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False)
        file.write('\n')
    print(json.dumps({'status':report['status'],'comparisons':len(values),
        'max_energy_residual_kj_mol':max(x['energy_residual_kj_mol'] for x in values),
        'max_force_residual_kj_mol_nm':max(x['max_force_residual_kj_mol_nm'] for x in values),
        'max_vector_set_symmetric_difference':max(x['axis_set_symmetric_difference'] for x in values)},indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
