#!/usr/bin/env python3
"""Diagnose parameter differences in a rejected WALP23/POPC assembly."""
import json
from pathlib import Path
import resource

import numpy as np
import parmed as pmd

import assemble_walp23_popc as assembly
import validate_popc_source_gromacs as bounded

GATE, ROOT = bounded.GATE, bounded.ROOT
PRIOR = GATE/'walp23-popc-assembly.json'
PROTOCOL = GATE/'WALP23_POPC_EXCEPTION_AUDIT_PROTOCOL.md'
REPORT = GATE/'walp23-popc-exception-audit.json'
ASSEMBLY = ROOT/'dev_archive/generated/walp23-popc-assembly-20261108'


def main():
    limit = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    if REPORT.exists():
        raise FileExistsError(REPORT)
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'failed' or 'exception parameters differ' not in prior['failure']['message']:
        raise ValueError('expected failed exception comparison')
    for name, digest in prior['input_sha256'].items():
        if bounded.sha(Path(name)) != digest:
            raise ValueError(f'prior input changed: {name}')
    for name, digest in prior['output_sha256'].items():
        if bounded.sha(Path(name)) != digest:
            raise ValueError(f'prior output changed: {name}')
    source = pmd.load_file(str(bounded.AMBER), xyz=str(bounded.CRD))
    combined = pmd.load_file(str(ASSEMBLY/'walp23-popc.prmtop'), xyz=str(ASSEMBLY/'walp23-popc.inpcrd'))
    source_xyz = np.asarray(source.coordinates)
    combined_xyz = np.asarray(combined.coordinates)
    lookup = {}
    for i, position in enumerate(source_xyz):
        key = tuple(np.round(position, 6))
        if key in lookup:
            raise ValueError('source coordinates do not uniquely identify atoms')
        lookup[key] = i
    keep = []
    for position in combined_xyz[373:]:
        key = tuple(np.round(position, 6))
        if key not in lookup:
            raise ValueError('assembled source coordinate not found')
        keep.append(lookup[key])
    if len(set(keep)) != len(keep) or keep != sorted(keep):
        raise ValueError('source mapping is duplicated or reordered')
    _, old, _ = assembly.topology_snapshot(bounded.AMBER)
    _, peptide, _ = assembly.topology_snapshot(ASSEMBLY/'peptide.prmtop')
    _, new, _ = assembly.topology_snapshot(ASSEMBLY/'walp23-popc.prmtop')
    mapping = {old_idx: new_idx+373 for new_idx, old_idx in enumerate(keep)}
    expected = {(mapping[i], mapping[j]): value for (i, j), value in old.items() if i in mapping and j in mapping}
    expected.update(peptide)
    if expected.keys() != new.keys():
        raise ValueError('exception pair sets differ')
    changed = [0, 0, 0]
    maximum = [0., 0., 0.]
    sigma_active = 0
    example = None
    for key, old_values in expected.items():
        new_values = new[key]
        for i in range(3):
            difference = abs(old_values[i]-new_values[i])
            maximum[i] = max(maximum[i], difference)
            if difference > 1e-8:
                changed[i] += 1
                if i == 1:
                    if abs(old_values[2]) > 1e-12 or abs(new_values[2]) > 1e-12:
                        sigma_active += 1
                    if example is None:
                        example = {'pair': key, 'old': old_values, 'new': new_values}
    result = {'schema_version': 1, 'status': 'completed', 'exception_pairs': len(expected),
              'retained_source_atoms': len(keep), 'components_changed_above_1e-8': changed,
              'max_absolute_differences': maximum, 'sigma_changes_with_nonzero_epsilon': sigma_active,
              'example_sigma_change': example,
              'input_sha256': {str(p): bounded.sha(p) for p in (Path(__file__).resolve(), PROTOCOL, PRIOR)},
              'limitations': 'Diagnostic only; no acceptance or physical force comparison.'}
    with REPORT.open('x') as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
