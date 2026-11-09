#!/usr/bin/env python3
"""Inspect a representative active 1-4 interaction lost in a rejected export."""
import json
from pathlib import Path
import resource

import numpy as np
import parmed as pmd

import assemble_walp23_popc as assembly
import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
ASSEMBLY = ROOT/'dev_archive/generated/walp23-popc-assembly-20261108'
REPORT = GATE/'walp23-popc-pair-loss-inspection.json'


def torsions(structure, pair):
    out = []
    for item in structure.dihedrals:
        if tuple(sorted((item.atom1.idx, item.atom4.idx))) != pair:
            continue
        typ = item.type
        out.append({'atoms': [item.atom1.idx, item.atom2.idx, item.atom3.idx, item.atom4.idx],
                    'ignore_end': item.ignore_end, 'improper': item.improper,
                    'scee': typ.scee, 'scnb': typ.scnb, 'phi_k': typ.phi_k,
                    'periodicity': typ.per, 'phase': typ.phase})
    return out


def main():
    limit = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    if REPORT.exists():
        raise FileExistsError(REPORT)
    audit = json.loads((GATE/'walp23-popc-exception-audit.json').read_text())
    if audit['components_changed_above_1e-8'][0] == 0:
        raise ValueError('no charge-product loss to inspect')
    source = pmd.load_file(str(bounded.AMBER), xyz=str(bounded.CRD))
    combined = pmd.load_file(str(ASSEMBLY/'walp23-popc.prmtop'), xyz=str(ASSEMBLY/'walp23-popc.inpcrd'))
    lookup = {tuple(np.round(v, 6)): i for i, v in enumerate(np.asarray(source.coordinates))}
    keep = [lookup[tuple(np.round(v, 6))] for v in np.asarray(combined.coordinates)[373:]]
    reverse = {i+373: old for i, old in enumerate(keep)}
    _, old, _ = assembly.topology_snapshot(bounded.AMBER)
    _, new, _ = assembly.topology_snapshot(ASSEMBLY/'walp23-popc.prmtop')
    for (i, j), new_values in new.items():
        if i < 373 or j < 373:
            continue
        old_pair = tuple(sorted((reverse[i], reverse[j])))
        old_values = old.get(old_pair)
        if old_values is not None and abs(old_values[0]-new_values[0]) > 1e-6:
            result = {'schema_version': 1, 'old_pair': old_pair, 'new_pair': [i, j],
                      'source_exception': old_values, 'assembled_exception': new_values,
                      'source_torsions': torsions(source, old_pair),
                      'assembled_torsions': torsions(combined, (i, j)),
                      'limitations': 'Representative post-failure diagnosis, not a corrected topology.'}
            with REPORT.open('x') as output:
                json.dump(result, output, indent=2, allow_nan=False)
                output.write('\n')
            print(json.dumps(result, indent=2))
            return
    raise ValueError('could not locate a representative loss')


if __name__ == '__main__':
    main()
