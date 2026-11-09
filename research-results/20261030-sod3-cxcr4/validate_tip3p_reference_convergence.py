#!/usr/bin/env python3
"""Check direct-Ewald TIP3P force, energy and pressure sensitivity."""
import json
from pathlib import Path
import resource

import numpy as np
from openmm import unit

import validate_popc_source_gromacs as base
import validate_tip3p_trajectory as trajectory

ROOT, GATE = trajectory.ROOT, trajectory.GATE
PROTOCOL = GATE/'TIP3P_REFERENCE_CONVERGENCE_PROTOCOL.md'
CAPTURE = GATE/'tip3p-minimized-trajectories.json'
REPORT = GATE/'tip3p-reference-convergence.json'


def main():
    if REPORT.exists():
        raise FileExistsError('refusing to overwrite convergence result')
    capture = json.loads(CAPTURE.read_text())
    if capture['status'] != 'passed':
        raise ValueError('trajectory capture has not passed')
    paths = [Path(__file__).resolve(), Path(trajectory.__file__).resolve(), PROTOCOL, CAPTURE,
             trajectory.FIXTURE_REPORT, trajectory.FIXTURE/'tip3p.pdb', trajectory.XML]
    for dt in (1, 2):
        path = trajectory.TRAJECTORIES/f'{dt}fs.json'
        expected = next(c for c in capture['cases'] if c['timestep_fs'] == dt)
        if base.sha(path) != expected['stdout_sha256']:
            raise ValueError('captured trajectory differs from its hash')
        paths.append(path)
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'cases': []}
    try:
        for dt in (1, 2):
            data = json.loads((trajectory.TRAJECTORIES/f'{dt}fs.json').read_text())
            for label, state in (('initial', data['frames'][0]), ('final', data['final_state'])):
                box = trajectory.vector(state['box_nm'], (3,))
                q = trajectory.whole_waters(trajectory.vector(state['positions_nm'], (trajectory.N, 3)), box)
                v = trajectory.vector(state['velocities_nm_ps'], (trajectory.N, 3))
                runs = []
                for tolerance in (1e-9, 1e-10):
                    trajectory.ACCURACY = tolerance
                    system, integ, ctx, masses, charges, sigmas, eps, pi, pj = trajectory.prepare_reference(q, v, box, dt)
                    state_values = ctx.getState(getEnergy=True, getForces=True)
                    energy = state_values.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                    force = np.asarray(state_values.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
                    pressure, crossings = trajectory.pressure(ctx, q, v, box, masses, charges, sigmas, eps, pi, pj)
                    if not np.isfinite(energy) or not np.isfinite(force).all() or not np.isfinite(pressure).all():
                        raise ValueError('nonfinite direct-Ewald reference')
                    runs.append((float(energy), force.copy(), pressure.copy(), crossings))
                    del ctx, integ, system
                coarse, fine = runs
                force_delta = np.abs(coarse[1]-fine[1])
                pressure_delta = np.abs(coarse[2]-fine[2])
                energy_delta = abs(coarse[0]-fine[0])
                item = {'timestep_fs': dt, 'state': label, 'energy_difference_kj_mol': energy_delta,
                        'energy_limit_kj_mol': .001+1e-6*abs(fine[0]),
                        'maximum_force_component_difference_kj_mol_nm': float(np.max(force_delta)),
                        'force_components_over_limit': int(np.sum(force_delta > .001+1e-5*np.abs(fine[1]))),
                        'pressure_difference_bar': pressure_delta.tolist(),
                        'pressure_limit_bar': (.05+1e-5*np.abs(fine[2])).tolist(),
                        'cutoff_crossings_coarse': coarse[3], 'cutoff_crossings_fine': fine[3]}
                item['passed'] = bool(energy_delta <= item['energy_limit_kj_mol'] and
                                      item['force_components_over_limit'] == 0 and
                                      np.all(pressure_delta <= .05+1e-5*np.abs(fine[2])))
                report['cases'].append(item)
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during convergence check')
        if len(report['cases']) == 4 and all(c['passed'] for c in report['cases']):
            report['status'] = 'passed'
        else:
            report['failure'] = 'one or more reference-accuracy comparisons failed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': report['cases']}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    main()
