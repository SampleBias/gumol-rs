#!/usr/bin/env python3
"""Verify constraints survived serialization of the exploratory restart."""
import json
from pathlib import Path

import numpy as np
from openmm import app, unit

import validate_popc_source_gromacs as bounded
import rigid_water_constraints as rigid

ROOT, GATE = bounded.ROOT, bounded.GATE
TOP = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108/walp23-popc.prmtop'
CRD = ROOT/'dev_archive/generated/walp23-rigid-diagnostic-checkpoint-20261109/diagnostic-only.inpcrd'
PRIOR = GATE/'walp23-rigid-diagnostic-checkpoint-20261109.json'
PROTOCOL = GATE/'WALP23_RIGID_CHECKPOINT_READBACK_PROTOCOL.md'
REPORT = GATE/'walp23-rigid-checkpoint-readback-20261109.json'


def main():
    result = {'schema_version': 1, 'status': 'failed', 'failure': None,
              'input_sha256': {str(p): bounded.sha(p) for p in (Path(__file__).resolve(), Path(rigid.__file__).resolve(), TOP, CRD, PRIOR, PROTOCOL)}}
    try:
        prior = json.loads(PRIOR.read_text())
        if prior['status'] != 'passed' or bounded.sha(TOP) != prior['input_sha256'][str(TOP)] or bounded.sha(CRD) != prior['restart_sha256']:
            raise ValueError('preparation report or input pins do not match')
        top, restart = app.AmberPrmtopFile(str(TOP)), app.AmberInpcrdFile(str(CRD))
        system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                                  constraints=app.HBonds, rigidWater=True, ewaldErrorTolerance=1e-6,
                                  removeCMMotion=False)
        water, _ = rigid.ensure_rigid_water(system, top.topology)
        if water != {'waters': 5109, 'added_hh_constraints': 5109, 'total_constraints': 24867}:
            raise ValueError('rigid-water reconstruction differs')
        xyz = np.asarray(restart.positions.value_in_unit(unit.nanometer))
        vectors = np.asarray(restart.boxVectors.value_in_unit(unit.nanometer))
        box = np.diag(vectors)
        if (xyz.shape != (30976, 3) or not np.isfinite(xyz).all() or not np.isfinite(vectors).all() or
                not np.allclose(vectors, np.diag(box), rtol=0, atol=1e-10) or
                not np.allclose(box, [6.2036, 6.23429, 7.94475], rtol=0, atol=1e-8) or
                system.getNumConstraints() != 24867):
            raise ValueError('invalid saved coordinates, cell or constraint count')
        error = 0.0
        for i in range(system.getNumConstraints()):
            a, b, target = system.getConstraintParameters(i)
            delta = xyz[a]-xyz[b]
            delta -= box*np.rint(delta/box)
            error = max(error, abs(np.linalg.norm(delta)/target.value_in_unit(unit.nanometer)-1))
        result['measurements'] = {'atoms': len(xyz), 'constraints': system.getNumConstraints(),
                                  'maximum_relative_constraint_error': error, 'cell_nm': box.tolist()}
        if error > 1e-4:
            raise ValueError('serialized constraint error exceeds the limit')
        result['status'] = 'passed'
    except Exception as error:
        result['failure'] = str(error)
    REPORT.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
