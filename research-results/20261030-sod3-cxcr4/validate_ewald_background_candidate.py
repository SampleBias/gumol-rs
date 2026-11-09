#!/usr/bin/env python3
"""Compare isolated background candidate and control to static references."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import openmm as mm

import prepare_ewald_background_candidate as prepare
import validate_ewald_charge_virial as base

GATE = base.GATE
REPORT = GATE / 'ewald-background-candidate.json'
PROTOCOL = GATE / 'EWALD_BACKGROUND_CANDIDATE_PROTOCOL.md'
BASELINE = base.ROOT/'dev_archive/generated/ewald-charged-virial-20261108/uncorrected-ewald-virial'
CORRECTED = base.BINARY
BOX = np.array([47., 53., 71.])
LAST_CHARGES = (-.2, .3, -.7, .8, -1.2)


def compare(energy, forces, virial, ref_e, ref_f, ref_w):
    return {'energy': bool(abs(energy-ref_e) <= .01+1e-5*abs(ref_e)),
            'forces': bool(np.all(np.abs(forces-ref_f) <= .01+1e-4*np.abs(ref_f))),
            'virial_diagonal': bool(np.all(np.abs(np.diag(virial)-ref_w) <= .01+1e-4*np.abs(ref_w)))}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    prior = json.loads(base.REPORT.read_text())
    followup = json.loads((GATE/'ewald-background-followup.json').read_text())
    if prior['status'] != 'failed' or followup['status'] != 'passed':
        raise ValueError('prerequisite observations do not match')
    if base.sha(BASELINE) != prior['input_sha256'][str(base.BINARY)]:
        raise ValueError('baseline binary differs')
    rel = prepare.REL
    if (prepare.DEST/rel).read_text() != prepare.candidate((base.SOURCE/rel).read_text()):
        raise ValueError('candidate source differs from prescribed patch')
    paths = [BASELINE, CORRECTED, base.SOURCE/rel, prepare.DEST/rel,
             base.ROOT/'examples/phase2_ewald_virial.rs', base.REPORT,
             GATE/'ewald-background-followup.json', prepare.PATCH, PROTOCOL,
             Path(__file__).resolve(), Path(prepare.__file__).resolve(), Path(base.__file__).resolve(),
             Path(base.base.__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    xyz = np.round(base.base.frame(BOX, 0), 7)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'openmm_version': mm.version.version, 'box_angstrom': BOX.tolist(),
              'coordinates_angstrom': xyz.tolist(), 'cases': [], 'failure': None,
              'limitations': 'Isolated Ewald research candidate; static synthetic configurations only.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-background-candidate-') as temp:
            for last in LAST_CHARGES:
                charges = np.array([.9, -.9, .5, -.5, .2, last])
                base.base.CHARGES = charges
                top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'
                top.write_text(base.base.topology())
                crd.write_text(base.base.coordinates(xyz, BOX))
                outputs = {}
                for name, binary in (('control', BASELINE), ('corrected', CORRECTED)):
                    proc = subprocess.run([str(binary), str(top), str(crd), '1e-5'],
                                          capture_output=True, text=True, env=env, timeout=60, check=True)
                    outputs[name] = base.parse_probe(proc.stdout, proc.stderr)
                ref_e, ref_f = base.reference(xyz, BOX, charges, 1e-10)
                ref_e9, _ = base.reference(xyz, BOX, charges, 1e-9)
                convergence = [abs(ref_e-ref_e9)]
                ref_w, step_errors = [], []
                for axis in range(3):
                    derivatives = []
                    for h in (1e-4, 5e-5):
                        energies = []
                        for sign in (1, -1):
                            pos, box = base.strain(xyz, BOX, axis, sign*h)
                            if base.pair_membership(pos, box) != base.pair_membership(xyz, BOX):
                                raise ValueError('a pair crossed the cutoff')
                            e10, _ = base.reference(pos, box, charges, 1e-10)
                            e9, _ = base.reference(pos, box, charges, 1e-9)
                            convergence.append(abs(e10-e9))
                            energies.append(e10)
                        derivatives.append(-(energies[0]-energies[1])/(2*h))
                    ref_w.append(derivatives[1])
                    step_errors.append(abs(derivatives[1]-derivatives[0]))
                ref_w = np.array(ref_w)
                e0, f0, w0, alpha0, k0 = outputs['control']
                e1, f1, w1, alpha1, k1 = outputs['corrected']
                background = -base.COULOMB * math.pi * float(sum(charges)**2)/(2*alpha0**2*np.prod(BOX))
                checks = {'matching_parameters': alpha0 == alpha1 and k0 == k1,
                          'reference_converged': max(convergence) < 1e-7,
                          'strain_step_converged': max(step_errors) < 1e-4,
                          'energy_shift': bool(abs((e1-e0)-background) <= 1e-8),
                          'virial_shift': bool(np.all(np.abs(np.diag(w1-w0)-background) <= 1e-8)),
                          'forces_unchanged': bool(np.max(np.abs(f1-f0)) <= 1e-8)}
                arms = {}
                for name, (e, f, w, _, _) in outputs.items():
                    arms[name] = {'energy_kj_mol': e, 'forces_kj_mol_nm': f.tolist(),
                                  'virial_kj_mol': w.tolist(), 'energy_delta_kj_mol': e-ref_e,
                                  'force_delta_kj_mol_nm': (f-ref_f).tolist(),
                                  'diagonal_virial_delta_kj_mol': (np.diag(w)-ref_w).tolist(),
                                  'checks': compare(e, f, w, ref_e, ref_f, ref_w)}
                report['cases'].append({'charges_e': charges.tolist(), 'net_charge_e': float(sum(charges)),
                    'topology_sha256': base.sha(top), 'coordinates_sha256': base.sha(crd),
                    'alpha_per_angstrom': alpha0, 'kmax': k0, 'background_kj_mol': background,
                    'reference_energy_kj_mol': ref_e, 'reference_forces_kj_mol_nm': ref_f.tolist(),
                    'reference_diagonal_virial_kj_mol': ref_w.tolist(),
                    'max_reference_energy_difference_kj_mol': max(convergence),
                    'strain_step_differences_kj_mol': step_errors, 'checks': checks, 'arms': arms})
        if len(report['cases']) != 5 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed input')
        corrected_pass = all(all(c['checks'].values()) and all(c['arms']['corrected']['checks'].values())
                             for c in report['cases'])
        sensitive = any(abs(c['net_charge_e']) > .1 and
                        (not c['arms']['control']['checks']['energy'] or
                         not c['arms']['control']['checks']['virial_diagonal']) for c in report['cases'])
        report['corrected_passed'] = corrected_pass
        report['uncorrected_sensitivity_passed'] = sensitive
        report['status'] = 'passed' if corrected_pass and sensitive else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'corrected_passed': report.get('corrected_passed'),
                      'uncorrected_sensitivity_passed': report.get('uncorrected_sensitivity_passed'),
                      'cases': [{'net_charge_e': c['net_charge_e'], 'checks': c['checks'],
                                 'control': c['arms']['control']['checks'],
                                 'corrected': c['arms']['corrected']['checks']} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
