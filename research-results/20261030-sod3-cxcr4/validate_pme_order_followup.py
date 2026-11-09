#!/usr/bin/env python3
"""Check PME interpolation orders on neutral and charged static fixtures."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

import prepare_pme_background_candidate as prepare
import validate_ewald_background_candidate as direct
import validate_ewald_charge_virial as base
import validate_pme_background_candidate as pme
import validate_pme_spacing_followup as spacing

GATE = base.GATE
REPORT = GATE/'pme-order-followup.json'
PROTOCOL = GATE/'PME_ORDER_FOLLOWUP_PROTOCOL.md'
BINARY = Path('/tmp/gumol-phase2-pme-corrected-target/release/examples/phase2_pme_order_virial')
EXAMPLE = base.ROOT/'examples/phase2_pme_order_virial.rs'


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    prior = json.loads(pme.REPORT.read_text())
    refs = json.loads(direct.REPORT.read_text())
    prior_spacing = json.loads(spacing.REPORT.read_text())
    if prior['status'] != 'failed' or prior_spacing['status'] != 'failed' or refs['status'] != 'passed':
        raise ValueError('prior outcomes differ from protocol')
    if base.sha(prepare.DEST/'examples/phase2_pme_order_virial.rs') != base.sha(EXAMPLE):
        raise ValueError('diagnostic source differs')
    for source in (prepare.DEST/prepare.PME, prepare.DEST/prepare.EWALD):
        if base.sha(source) != prior['input_sha256'][str(source)]:
            raise ValueError('candidate source differs from prior comparison')
    paths = [BINARY, EXAMPLE, prepare.DEST/prepare.PME, prepare.DEST/prepare.EWALD,
             pme.REPORT, spacing.REPORT, direct.REPORT, PROTOCOL, Path(__file__).resolve(),
             Path(base.__file__).resolve(), Path(base.base.__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    xyz, box = np.asarray(refs['coordinates_angstrom']), np.asarray(refs['box_angstrom'])
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'limits': {'address_space_bytes': spacing.LIMIT, 'wall_seconds': 90},
              'cases': [], 'failure': None,
              'limitations': 'Unbonded synthetic states; solver replacement omits special-pair import.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-pme-order-') as temp:
            for prior_case, ref in zip(prior['cases'], refs['cases']):
                charge = prior_case['net_charge_e']
                if not (abs(charge) < 1e-12 or abs(abs(charge)-1.) < 1e-12):
                    continue
                if prior_case['charges_e'] != ref['charges_e']:
                    raise ValueError('prior charge patterns differ')
                base.base.CHARGES = np.asarray(prior_case['charges_e'])
                top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'
                top.write_text(base.base.topology())
                crd.write_text(base.base.coordinates(xyz, box))
                if base.sha(top) != ref['topology_sha256'] or base.sha(crd) != ref['coordinates_sha256']:
                    raise ValueError('reference fixture mismatch')
                ref_e = ref['reference_energy_kj_mol']
                ref_f = np.asarray(ref['reference_forces_kj_mol_nm'])
                ref_w = np.asarray(ref['reference_diagonal_virial_kj_mol'])
                for order in (4, 6, 8):
                    started = time.monotonic()
                    proc = subprocess.run([str(BINARY), str(top), str(crd), '1e-5', '.5', str(order)],
                                          capture_output=True, text=True, env=env, timeout=90,
                                          preexec_fn=spacing.address_limit, check=True)
                    elapsed = time.monotonic()-started
                    energy, forces, virial, alpha, kmax = base.parse_probe(proc.stdout, proc.stderr)
                    prev = prior_case['arms']['corrected']
                    diff = max(abs(energy-prev['energy_kj_mol']),
                               float(np.max(np.abs(forces-np.asarray(prev['forces_kj_mol_nm'])))),
                               float(np.max(np.abs(virial-np.asarray(prev['virial_kj_mol'])))))
                    report['cases'].append({'net_charge_e': charge, 'order': order,
                        'wall_seconds': elapsed, 'alpha_per_angstrom': alpha, 'kmax_diagnostic': kmax,
                        'energy_kj_mol': energy, 'forces_kj_mol_nm': forces.tolist(),
                        'virial_kj_mol': virial.tolist(), 'energy_error_kj_mol': abs(energy-ref_e),
                        'max_force_error_kj_mol_nm': float(np.max(np.abs(forces-ref_f))),
                        'max_diagonal_virial_error_kj_mol': float(np.max(np.abs(np.diag(virial)-ref_w))),
                        'difference_from_order4': diff,
                        'checks': direct.compare(energy, forces, virial, ref_e, ref_f, ref_w)})
        if len(report['cases']) != 9 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('incomplete cases or changed inputs')
        control = next(c for c in report['cases'] if abs(c['net_charge_e']) < 1e-12 and c['order'] == 4)
        report['reproduces_original'] = control['difference_from_order4'] <= 1e-8
        report['order4_force_control_failed'] = not control['checks']['forces']
        report['higher_orders_passed'] = all(all(c['checks'].values()) for c in report['cases'] if c['order'] in (6, 8))
        report['status'] = 'passed' if all(report[k] for k in ('reproduces_original',
                                      'order4_force_control_failed', 'higher_orders_passed')) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'reproduces_original': report.get('reproduces_original'),
        'order4_force_control_failed': report.get('order4_force_control_failed'),
        'higher_orders_passed': report.get('higher_orders_passed'),
        'cases': [{k: c[k] for k in ('net_charge_e', 'order', 'energy_error_kj_mol',
                  'max_force_error_kj_mol_nm', 'max_diagonal_virial_error_kj_mol', 'checks')}
                  for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
