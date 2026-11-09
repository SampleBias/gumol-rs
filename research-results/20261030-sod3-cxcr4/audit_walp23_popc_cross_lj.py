#!/usr/bin/env python3
"""Audit all newly mixed peptide/environment Lennard-Jones type pairs."""
import json
from pathlib import Path
import resource

import numpy as np
import parmed as pmd

import assemble_walp23_popc as assembly
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
PRIOR = GATE/'walp23-popc-exception-repair.json'
PROTOCOL = GATE/'WALP23_POPC_CROSS_LJ_PROTOCOL.md'
TOP = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108/walp23-popc.prmtop'
REPORT = GATE/'walp23-popc-cross-lj.json'


def main():
    limit = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    if REPORT.exists():
        raise FileExistsError(REPORT)
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed' or prior['output_sha256'][str(TOP)] != base.sha(TOP):
        raise ValueError('repaired assembly identity differs')
    parm = pmd.load_file(str(TOP))
    particles, _, _ = assembly.topology_snapshot(TOP)
    types = np.asarray(parm.parm_data['ATOM_TYPE_INDEX'], dtype=int)-1
    peptide = {int(types[i]): i for i in range(373)}
    environment = {int(types[i]): i for i in range(373, len(types))}
    ntypes = parm.ptr('NTYPES')
    errors = []
    for a, i in sorted(peptide.items()):
        for b, j in sorted(environment.items()):
            index = int(parm.parm_data['NONBONDED_PARM_INDEX'][a*ntypes+b])-1
            if index < 0:
                raise ValueError('unsupported cross pair index')
            actual = np.asarray([parm.parm_data['LENNARD_JONES_ACOEF'][index],
                                 parm.parm_data['LENNARD_JONES_BCOEF'][index]], dtype=float)
            sigma_angstrom = 5*(particles[i, 2]+particles[j, 2])
            epsilon_kcal = np.sqrt(particles[i, 3]*particles[j, 3])/4.184
            expected = np.asarray([4*epsilon_kcal*sigma_angstrom**12, 4*epsilon_kcal*sigma_angstrom**6])
            if not np.isfinite(actual).all() or not np.isfinite(expected).all():
                raise ValueError('nonfinite cross-pair parameters')
            error = np.abs(actual-expected)
            if np.any(error > 1e-8+1e-6*np.abs(expected)):
                raise ValueError(f'cross LJ mismatch for types {a},{b}: {actual} versus {expected}')
            errors.extend(error.tolist())
    result = {'schema_version': 1, 'status': 'passed', 'peptide_types': len(peptide),
              'environment_types': len(environment), 'type_pairs_checked': len(peptide)*len(environment),
              'max_absolute_coefficient_difference_amber_units': max(errors, default=0.),
              'input_sha256': {str(p): base.sha(p) for p in (Path(__file__).resolve(), PROTOCOL, PRIOR, TOP)},
              'limitations': 'Cross-mixing parameter audit only; no physical membrane validation.'}
    with REPORT.open('x') as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
