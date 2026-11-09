#!/usr/bin/env python3
"""Test a charged-cell background hypothesis on new charge signs and cell."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import openmm as mm

import validate_ewald_charge_virial as first

GATE = first.GATE
PROTOCOL = GATE / 'EWALD_BACKGROUND_FOLLOWUP_PROTOCOL.md'
REPORT = GATE / 'ewald-background-followup.json'
BOX = np.array([41., 48., 83.])
LAST_CHARGES = (-.2, .3, -.7, .8, -1.2)


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    previous = json.loads(first.REPORT.read_text())
    if previous['status'] != 'failed' or previous['failure'] is not None:
        raise ValueError('first comparison did not yield the expected recorded failure')
    paths = [first.BINARY, first.SOURCE/'gumol-core/src/energy/global/ewald.rs',
             first.ROOT/'examples/phase2_ewald_virial.rs', first.REPORT,
             Path(first.__file__).resolve(), Path(first.base.__file__).resolve(),
             Path(__file__).resolve(), PROTOCOL]
    pins = {str(p): first.sha(p) for p in paths}
    for p in (first.BINARY, first.SOURCE/'gumol-core/src/energy/global/ewald.rs',
              first.ROOT/'examples/phase2_ewald_virial.rs'):
        if pins[str(p)] != previous['input_sha256'][str(p)]:
            raise ValueError('candidate identity differs from first comparison')
    xyz = np.round(first.base.frame(BOX, 1), 7)
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'openmm_version': mm.version.version, 'box_angstrom': BOX.tolist(),
              'coordinates_angstrom': xyz.tolist(), 'cases': [], 'failure': None,
              'limitations': 'Synthetic static Ewald cases; diagnostic background hypothesis only.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-background-followup-') as temp:
            for last in LAST_CHARGES:
                charges = np.array([.9, -.9, .5, -.5, .2, last])
                first.base.CHARGES = charges
                top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'
                top.write_text(first.base.topology())
                crd.write_text(first.base.coordinates(xyz, BOX))
                process = subprocess.run([str(first.BINARY), str(top), str(crd), '1e-5'],
                                         capture_output=True, text=True, env=env,
                                         timeout=60, check=True)
                energy, forces, virial, alpha, kmax = first.parse_probe(process.stdout, process.stderr)
                ref_energy, ref_forces = first.reference(xyz, BOX, charges, 1e-10)
                ref_energy9, _ = first.reference(xyz, BOX, charges, 1e-9)
                convergence = [abs(ref_energy9-ref_energy)]
                diagonal = []
                step_errors = []
                for axis in range(3):
                    derivatives = []
                    for h in (1e-4, 5e-5):
                        energies = []
                        for sign in (1, -1):
                            pos, box = first.strain(xyz, BOX, axis, sign*h)
                            if first.pair_membership(pos, box) != first.pair_membership(xyz, BOX):
                                raise ValueError('a pair crossed the real-space cutoff')
                            e10, _ = first.reference(pos, box, charges, 1e-10)
                            e9, _ = first.reference(pos, box, charges, 1e-9)
                            convergence.append(abs(e10-e9))
                            energies.append(e10)
                        derivatives.append(-(energies[0]-energies[1])/(2*h))
                    diagonal.append(derivatives[1])
                    step_errors.append(abs(derivatives[1]-derivatives[0]))
                diagonal = np.array(diagonal)
                background = -first.COULOMB * math.pi * float(sum(charges)**2) / (2*alpha**2*np.prod(BOX))
                energy_delta = energy-ref_energy
                force_delta = forces-ref_forces
                virial_delta = np.diag(virial)-diagonal
                checks = {'reference_energy_converged': max(convergence) < 1e-7,
                          'strain_step_converged': max(step_errors) < 1e-4,
                          'forces': bool(np.all(np.abs(force_delta) <= .01 + 1e-4*np.abs(ref_forces))),
                          'energy_background_hypothesis': bool(abs(energy_delta+background) <= .002),
                          'virial_background_hypothesis': bool(np.all(np.abs(virial_delta+background) <= .002))}
                report['cases'].append({'charges_e': charges.tolist(), 'net_charge_e': float(sum(charges)),
                    'topology_sha256': first.sha(top), 'coordinates_sha256': first.sha(crd),
                    'alpha_per_angstrom': alpha, 'kmax': kmax,
                    'energy_kj_mol': energy, 'reference_energy_kj_mol': ref_energy,
                    'energy_delta_kj_mol': energy_delta, 'forces_kj_mol_nm': forces.tolist(),
                    'reference_forces_kj_mol_nm': ref_forces.tolist(),
                    'virial_kj_mol': virial.tolist(), 'reference_diagonal_virial_kj_mol': diagonal.tolist(),
                    'diagonal_virial_delta_kj_mol': virial_delta.tolist(), 'background_kj_mol': background,
                    'background_energy_residual_kj_mol': energy_delta+background,
                    'background_virial_residual_kj_mol': (virial_delta+background).tolist(),
                    'max_reference_energy_difference_kj_mol': max(convergence),
                    'strain_step_differences_kj_mol': step_errors,
                    'checks': checks, 'passed': all(checks.values())})
        if len(report['cases']) != 5 or any(first.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'cases': [{k: c[k] for k in ('net_charge_e', 'checks', 'energy_delta_kj_mol',
                   'background_kj_mol', 'background_energy_residual_kj_mol',
                   'background_virial_residual_kj_mol')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
