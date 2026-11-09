#!/usr/bin/env python3
"""Compare failed TIP3P replay forces and pressure at identical states."""
import json
from pathlib import Path
import resource

import numpy as np
from openmm import unit

import validate_popc_source_gromacs as base
import validate_tip3p_trajectory as ref

ROOT, GATE = ref.ROOT, ref.GATE
PROTOCOL = GATE/'TIP3P_SAME_STATE_DIAGNOSTIC_PROTOCOL.md'
REPORT = GATE/'tip3p-same-state-diagnostic.json'
STEPS = (0, 25, 50, 100, 200, 300, 400, 499)


def main():
    if REPORT.exists():
        raise FileExistsError('refusing to overwrite diagnostic')
    paths = [Path(__file__).resolve(), Path(ref.__file__).resolve(), PROTOCOL, ref.XML, ref.CAPTURE,
             ref.FIXTURE_REPORT, ref.FIXTURE/'tip3p.pdb']
    for dt in (1, 2):
        failed = GATE/f'tip3p-minimized-independent-reference-{dt}fs.json'
        if json.loads(failed.read_text())['status'] != 'failed':
            raise ValueError('expected failed replay is missing')
        paths.extend((failed, ref.TRAJECTORIES/f'{dt}fs.json'))
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'cases': []}
    try:
        capture = json.loads(ref.CAPTURE.read_text())
        for dt in (1, 2):
            path = ref.TRAJECTORIES/f'{dt}fs.json'
            expected = next(c for c in capture['cases'] if c['timestep_fs'] == dt)
            if base.sha(path) != expected['stdout_sha256']:
                raise ValueError('trajectory differs from capture hash')
            data = json.loads(path.read_text())
            for step in STEPS:
                frame = data['frames'][step]
                box = ref.vector(frame['box_nm'], (3,))
                q = ref.whole_waters(ref.vector(frame['positions_nm'], (ref.N, 3)), box)
                v = ref.vector(frame['velocities_nm_ps'], (ref.N, 3))
                system, integ, ctx, masses, charges, sigmas, eps, pi, pj = ref.prepare_reference(q, v, box, dt)
                forces = ref.vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
                    unit.kilojoule_per_mole/unit.nanometer), (ref.N, 3))
                pressure, crossings = ref.pressure(ctx, q, v, box, masses, charges, sigmas, eps, pi, pj)
                actual_force = ref.vector(frame['forces_kj_mol_nm'], (ref.N, 3))
                actual_pressure = ref.vector(frame['pressure_bar'], (3,))
                fdelta, pdelta = np.abs(actual_force-forces), np.abs(actual_pressure-pressure)
                failures = fdelta > .01+1e-4*np.abs(forces)
                index = np.unravel_index(np.argmax(fdelta), fdelta.shape)
                item = {'timestep_fs': dt, 'step': step,
                        'max_force_error_kj_mol_nm': float(np.max(fdelta)),
                        'max_force_error_index': [int(index[0]), int(index[1])],
                        'force_components_over_limit': int(np.sum(failures)),
                        'pressure_error_bar': pdelta.tolist(),
                        'pressure_limit_bar': (.25+1e-4*np.abs(pressure)).tolist(),
                        'pressure_components_over_limit': int(np.sum(pdelta > .25+1e-4*np.abs(pressure))),
                        'cutoff_crossings': crossings}
                report['cases'].append(item)
                del ctx, integ, system
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during diagnosis')
        report['status'] = 'completed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': report['cases']}))
    if report['status'] != 'completed':
        raise SystemExit(1)


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    main()
