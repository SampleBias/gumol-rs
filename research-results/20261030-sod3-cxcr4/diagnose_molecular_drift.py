#!/usr/bin/env python3
"""Compare matched constrained-drift projections after the trajectory failure."""
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import openmm as mm
from openmm import unit

import validate_molecular_barostat_candidate as original
import validate_molecular_pressure_reference as molecular
import validate_coupled_constraint_pressure as coupled
import fullstep_pressure_reference as prior
import validate_hydrogen_branch_gmx_settings as fixture

GATE = coupled.GATE
PROTOCOL = GATE/'MOLECULAR_DRIFT_STAGE_PROTOCOL.md'
REPORT = GATE/'molecular-drift-stage.json'
STEPS = (0, 1, 10, 100, 500, 999)


def inverse_scaling(q_after, scale):
    result = q_after.copy()
    for group in molecular.GROUPS:
        indices = list(group)
        centroid = np.mean(q_after[indices], axis=0)
        result[indices] -= ((scale-1.)/scale)*centroid
    return result


def scaling(q_before, scale):
    result = q_before.copy()
    for group in molecular.GROUPS:
        indices = list(group)
        centroid = np.mean(q_before[indices], axis=0)
        result[indices] += (scale-1.)*centroid
    return result


def gap(a, b, box):
    difference = a-b
    difference -= box*np.rint(difference/box)
    return float(np.max(np.abs(difference)))


def stage(q, v, box, timestep, actual, scale):
    restored = inverse_scaling(actual, scale)
    inverse_error = float(np.max(np.abs(scaling(restored, scale)-actual)))
    base, base_integrator, barostat, apply_context = molecular.context(q, v, box)
    # The candidate target is exactly 0.109 nm; retain the previous test's
    # recorded rounded-target trajectory separately.
    copied = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(base))
    for i in range(copied.getNumConstraints()):
        p1, p2, _ = copied.getConstraintParameters(i)
        copied.setConstraintParameters(i, p1, p2, .109*unit.nanometer)
    apply_integrator = mm.VerletIntegrator(timestep/1000.*unit.picoseconds)
    ctx_apply = mm.Context(copied, apply_integrator, mm.Platform.getPlatformByName('Reference'))
    ctx_apply.setPositions(q*unit.nanometer)
    ctx_apply.setVelocities(v*unit.nanometer/unit.picosecond)
    force = original.state_force(ctx_apply)
    h = timestep/1000.
    trial = q+h*(v+.5*h*force/molecular.MASSES[:, None])
    ctx_apply.setPositions(trial*unit.nanometer)
    ctx_apply.applyConstraints(1e-12)
    pos_apply = original.vector(ctx_apply.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))

    integ = mm.CustomIntegrator(h*unit.picoseconds)
    integ.setConstraintTolerance(1e-12)
    integ.addPerDofVariable('trial', 0.)
    integ.addComputePerDof('v', 'v+0.5*dt*f/m')
    integ.addComputePerDof('x', 'x+dt*v')
    integ.addComputePerDof('trial', 'x')
    integ.addConstrainPositions()
    integ.addComputePerDof('v', 'v+(x-trial)/dt')
    ctx_custom = mm.Context(copied, integ, mm.Platform.getPlatformByName('Reference'))
    ctx_custom.setPositions(q*unit.nanometer)
    ctx_custom.setVelocities(v*unit.nanometer/unit.picosecond)
    integ.step(1)
    pos_custom = original.vector(ctx_custom.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))
    errors = {'inverse_scale_nm': inverse_error, 'apply_vs_gumol_nm': gap(pos_apply, restored, box),
              'custom_vs_gumol_nm': gap(pos_custom, restored, box),
              'apply_vs_custom_nm': gap(pos_apply, pos_custom, box),
              'gumol_bond_nm': float(original.bond_error(restored, box)),
              'apply_bond_nm': float(original.bond_error(pos_apply, box)),
              'custom_bond_nm': float(original.bond_error(pos_custom, box))}
    return {'errors': errors, 'inverse_passed': inverse_error < 1e-12,
            'apply_match': errors['apply_vs_gumol_nm'] < 1e-9,
            'custom_match': errors['custom_vs_gumol_nm'] < 1e-9}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    previous = json.loads(original.REPORT.read_text())
    if previous['status'] != 'failed' or len(previous['cases']) != 4:
        raise ValueError('expected failed candidate trajectory')
    files = [PROTOCOL, original.REPORT, Path(__file__).resolve(), Path(original.__file__).resolve(),
             Path(molecular.__file__).resolve(), Path(fixture.__file__).resolve(),
             original.EXAMPLE, original.BINARY, Path(mm._openmm.__file__).resolve()]
    pins = {str(path): coupled.sha(path) for path in files}
    for path in (original.EXAMPLE, original.BINARY):
        if previous['input_sha256'].get(str(path)) != pins[str(path)]:
            raise ValueError('candidate input changed since failed trajectory')
    report = {'schema_version': 1, 'kind': 'molecular-drift-stage', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'cases': [], 'failure': None,
              'limitations': 'Matched projection stages; no trajectory, pressure or ensemble validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-molecular-drift-') as name:
            for cell in (0, 1):
                for timestep in (1., 2.):
                    path = Path(name)/f'cell{cell}-{int(timestep)}.gro'
                    path.write_text(fixture.fixture(cell))
                    env = dict(os.environ, OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
                    data = json.loads(subprocess.check_output([str(original.BINARY), str(path), str(timestep)], env=env, text=True))
                    if len(data['frames']) != 1001:
                        raise ValueError('incomplete candidate trajectory')
                    case = {'cell_index': cell, 'timestep_fs': timestep, 'stages': []}
                    report['cases'].append(case)
                    for step in STEPS:
                        before, after = data['frames'][step], data['frames'][step+1]
                        q = original.vector(before['positions_nm'], (5, 3))
                        v = original.vector(before['velocities_nm_ps'], (5, 3))
                        box = original.vector(before['box_nm'], (3,))
                        actual = original.vector(after['positions_nm'], (5, 3))
                        scale_matrix = original.vector(before['applied_scale'], (3, 3))
                        if np.max(np.abs(scale_matrix-np.diag(np.diag(scale_matrix)))) > 1e-12:
                            raise ValueError('unexpected shear')
                        value = stage(q, v, box, timestep, actual, np.diag(scale_matrix))
                        value['step'] = step
                        case['stages'].append(value)
                    print(json.dumps({'cell': cell, 'timestep_fs': timestep,
                        'apply_matches': sum(x['apply_match'] for x in case['stages']),
                        'custom_matches': sum(x['custom_match'] for x in case['stages'])}), flush=True)
        if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during stage investigation')
        report['status'] = 'complete' if len(report['cases']) == 4 and all(s['inverse_passed'] for c in report['cases'] for s in c['stages']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'complete':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
