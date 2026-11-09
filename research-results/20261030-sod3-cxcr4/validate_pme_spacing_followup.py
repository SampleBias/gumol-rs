#!/usr/bin/env python3
"""Prospective bounded grid-spacing study of a failed PME fixture."""
import json
import os
from pathlib import Path
import resource
import subprocess
import tempfile
import time

import numpy as np

import prepare_pme_background_candidate as prepare
import validate_ewald_background_candidate as direct
import validate_ewald_charge_virial as base
import validate_pme_background_candidate as pme

GATE = base.GATE
REPORT = GATE/'pme-spacing-followup.json'
PROTOCOL = GATE/'PME_SPACING_FOLLOWUP_PROTOCOL.md'
BINARY = Path('/tmp/gumol-phase2-pme-corrected-target/release/examples/phase2_pme_spacing_virial')
EXAMPLE = base.ROOT/'examples/phase2_pme_spacing_virial.rs'
LIMIT = 2 * 1024**3


def address_limit():
    resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    failed = json.loads(pme.REPORT.read_text())
    references = json.loads(direct.REPORT.read_text())
    if failed['status'] != 'failed' or references['status'] != 'passed':
        raise ValueError('prior outcomes differ from protocol')
    if base.sha(prepare.DEST/'examples/phase2_pme_spacing_virial.rs') != base.sha(EXAMPLE):
        raise ValueError('diagnostic source mismatch')
    for source in (prepare.DEST/prepare.PME, prepare.DEST/prepare.EWALD):
        if base.sha(source) != failed['input_sha256'][str(source)]:
            raise ValueError('candidate source differs from failed comparison')
    paths = [BINARY, EXAMPLE, prepare.DEST/prepare.PME, prepare.DEST/prepare.EWALD,
             pme.REPORT, direct.REPORT, PROTOCOL, Path(__file__).resolve(),
             Path(base.__file__).resolve(), Path(base.base.__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    prior = next(c for c in failed['cases'] if abs(c['net_charge_e']) < 1e-12)
    ref = next(c for c in references['cases'] if abs(c['net_charge_e']) < 1e-12)
    xyz = np.asarray(references['coordinates_angstrom'])
    box = np.asarray(references['box_angstrom'])
    charges = np.asarray(prior['charges_e'])
    ref_e, ref_f = ref['reference_energy_kj_mol'], np.asarray(ref['reference_forces_kj_mol_nm'])
    ref_w = np.asarray(ref['reference_diagonal_virial_kj_mol'])
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'limits': {'address_space_bytes': LIMIT, 'wall_seconds': 90},
              'cases': [], 'failure': None,
              'limitations': 'One neutral static fixture, research-only mesh, not production validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-pme-spacing-') as temp:
            base.base.CHARGES = charges
            top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'
            top.write_text(base.base.topology())
            crd.write_text(base.base.coordinates(xyz, box))
            if base.sha(top) != prior['topology_sha256'] or base.sha(crd) != prior['coordinates_sha256']:
                raise ValueError('fixture differs from recorded state')
            for spacing in (.5, .35, .25):
                started = time.monotonic()
                proc = subprocess.run([str(BINARY), str(top), str(crd), '1e-5', str(spacing)],
                                      capture_output=True, text=True, env=env, timeout=90,
                                      preexec_fn=address_limit, check=True)
                elapsed = time.monotonic()-started
                energy, forces, virial, alpha, kmax = base.parse_probe(proc.stdout, proc.stderr)
                prev = prior['arms']['corrected']
                repeat_max = max(abs(energy-prev['energy_kj_mol']),
                                 float(np.max(np.abs(forces-np.asarray(prev['forces_kj_mol_nm'])))),
                                 float(np.max(np.abs(virial-np.asarray(prev['virial_kj_mol'])))))
                report['cases'].append({'spacing_angstrom': spacing, 'wall_seconds': elapsed,
                    'alpha_per_angstrom': alpha, 'kmax_diagnostic': kmax,
                    'energy_kj_mol': energy, 'forces_kj_mol_nm': forces.tolist(),
                    'virial_kj_mol': virial.tolist(), 'energy_error_kj_mol': abs(energy-ref_e),
                    'max_force_error_kj_mol_nm': float(np.max(np.abs(forces-ref_f))),
                    'max_diagonal_virial_error_kj_mol': float(np.max(np.abs(np.diag(virial)-ref_w))),
                    'max_difference_from_original_0_5': repeat_max,
                    'checks': direct.compare(energy, forces, virial, ref_e, ref_f, ref_w)})
        if len(report['cases']) != 3 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('incomplete cases or changed inputs')
        cases = report['cases']
        report['reproduces_original'] = cases[0]['max_difference_from_original_0_5'] <= 1e-8
        report['force_errors_strictly_decrease'] = all(cases[i]['max_force_error_kj_mol_nm'] >
                                                       cases[i+1]['max_force_error_kj_mol_nm'] for i in (0, 1))
        report['virial_errors_strictly_decrease'] = all(cases[i]['max_diagonal_virial_error_kj_mol'] >
                                                        cases[i+1]['max_diagonal_virial_error_kj_mol'] for i in (0, 1))
        report['finest_meets_bounds'] = all(cases[-1]['checks'].values())
        report['status'] = 'passed' if all(report[k] for k in ('reproduces_original',
            'force_errors_strictly_decrease', 'virial_errors_strictly_decrease', 'finest_meets_bounds')) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'cases': [{k: c[k] for k in ('spacing_angstrom', 'wall_seconds',
                                'energy_error_kj_mol', 'max_force_error_kj_mol_nm',
                                'max_diagonal_virial_error_kj_mol', 'checks')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
