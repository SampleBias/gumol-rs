#!/usr/bin/env python3
"""Compare isolated PME background arms with retained direct-Ewald references."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

import prepare_pme_background_candidate as prepare
import validate_ewald_background_candidate as reference
import validate_ewald_charge_virial as base

GATE = base.GATE
REPORT = GATE/'pme-background-candidate.json'
PROTOCOL = GATE/'PME_BACKGROUND_CANDIDATE_PROTOCOL.md'
BASELINE = base.ROOT/'dev_archive/generated/ewald-charged-virial-20261108/uncorrected-pme-virial'
CORRECTED = Path('/tmp/gumol-phase2-pme-corrected-target/release/examples/phase2_pme_virial')


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    prior = json.loads(reference.REPORT.read_text())
    if prior['status'] != 'passed':
        raise ValueError('direct-Ewald comparison not passed')
    paths = [BASELINE, CORRECTED, prepare.BASE/prepare.PME, prepare.BASE/prepare.EWALD,
             prepare.DEST/prepare.PME, prepare.DEST/prepare.EWALD, prepare.ROOT/prepare.EXAMPLE,
             PROTOCOL, prepare.PATCH, reference.REPORT, Path(__file__).resolve(),
             Path(prepare.__file__).resolve(), Path(reference.__file__).resolve(),
             Path(base.__file__).resolve(), Path(base.base.__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    if (pins[str(BASELINE)] == pins[str(CORRECTED)] or
            pins[str(prepare.BASE/prepare.PME)] == pins[str(prepare.DEST/prepare.PME)]):
        raise ValueError('corrected and baseline artifacts are unexpectedly identical')
    for tree in (prepare.BASE, prepare.DEST):
        if base.sha(tree/prepare.EXAMPLE) != base.sha(prepare.ROOT/prepare.EXAMPLE):
            raise ValueError('diagnostic source differs')
    xyz = np.asarray(prior['coordinates_angstrom'])
    box = np.asarray(prior['box_angstrom'])
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'box_angstrom': box.tolist(), 'coordinates_angstrom': xyz.tolist(),
              'cases': [], 'failure': None,
              'limitations': 'Static synthetic PME, reused direct-Ewald references, no full production validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-pme-background-') as temp:
            for prior_case in prior['cases']:
                charges = np.asarray(prior_case['charges_e'])
                base.base.CHARGES = charges
                top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'
                top.write_text(base.base.topology())
                crd.write_text(base.base.coordinates(xyz, box))
                if (base.sha(top) != prior_case['topology_sha256'] or
                        base.sha(crd) != prior_case['coordinates_sha256']):
                    raise ValueError('fixture differs from pinned direct-Ewald reference')
                outputs = {}
                for name, binary in (('control', BASELINE), ('corrected', CORRECTED)):
                    proc = subprocess.run([str(binary), str(top), str(crd), '1e-5'],
                                          capture_output=True, text=True, env=env, timeout=90, check=True)
                    outputs[name] = base.parse_probe(proc.stdout, proc.stderr)
                e0, f0, w0, alpha0, k0 = outputs['control']
                e1, f1, w1, alpha1, k1 = outputs['corrected']
                background = -base.COULOMB*math.pi*float(sum(charges)**2)/(2*alpha0**2*np.prod(box))
                ref_e = prior_case['reference_energy_kj_mol']
                ref_f = np.asarray(prior_case['reference_forces_kj_mol_nm'])
                ref_w = np.asarray(prior_case['reference_diagonal_virial_kj_mol'])
                checks = {'matching_parameters': alpha0 == alpha1 and k0 == k1,
                          'energy_shift': bool(abs((e1-e0)-background) <= 1e-8),
                          'virial_shift': bool(np.all(np.abs(np.diag(w1-w0)-background) <= 1e-8)),
                          'forces_unchanged': bool(np.max(np.abs(f1-f0)) <= 1e-8)}
                arms = {}
                for name, (energy, force, virial, _, _) in outputs.items():
                    arms[name] = {'energy_kj_mol': energy, 'forces_kj_mol_nm': force.tolist(),
                                  'virial_kj_mol': virial.tolist(), 'energy_delta_kj_mol': energy-ref_e,
                                  'force_delta_kj_mol_nm': (force-ref_f).tolist(),
                                  'diagonal_virial_delta_kj_mol': (np.diag(virial)-ref_w).tolist(),
                                  'checks': reference.compare(energy, force, virial, ref_e, ref_f, ref_w)}
                report['cases'].append({'charges_e': charges.tolist(), 'net_charge_e': float(sum(charges)),
                    'topology_sha256': base.sha(top), 'coordinates_sha256': base.sha(crd),
                    'alpha_per_angstrom': alpha0, 'kmax': k0, 'background_kj_mol': background,
                    'checks': checks, 'arms': arms})
        if len(report['cases']) != 5 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        corrected = all(all(c['checks'].values()) and all(c['arms']['corrected']['checks'].values())
                        for c in report['cases'])
        sensitive = any(abs(c['net_charge_e']) > .1 and
                        (not c['arms']['control']['checks']['energy'] or
                         not c['arms']['control']['checks']['virial_diagonal']) for c in report['cases'])
        report['corrected_passed'] = corrected
        report['uncorrected_sensitivity_passed'] = sensitive
        report['status'] = 'passed' if corrected and sensitive else 'failed'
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
