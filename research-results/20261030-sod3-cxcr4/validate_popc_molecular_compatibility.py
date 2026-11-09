#!/usr/bin/env python3
"""Bounded one-step compatibility check on a cropped POPC Amber fixture."""
import json
import math
import os
from pathlib import Path
import tempfile

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as bounded

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_MOLECULAR_COMPATIBILITY_PROTOCOL.md'
REPORT = GATE/'popc-molecular-compatibility.json'
PRIOR = GATE/'pme-amber-popc-reference.json'
EXAMPLE = ROOT/'examples/phase2_popc_molecular_compatibility.rs'
BINARY = Path('/tmp/gumol-phase2-clean-cli-20261108/release/examples/phase2_popc_molecular_compatibility')
FIXTURE = ROOT/'dev_archive/generated/ewald-revised-rule-20261108/gumol-ewald-unseen-states-20261108/13061'
TOP, CRD = FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd'


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    prior = json.loads(PRIOR.read_text())
    for path in (TOP, CRD):
        if prior['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError('cropped POPC input identity differs from prior reference')
    files = [PROTOCOL, PRIOR, Path(__file__).resolve(), Path(bounded.__file__).resolve(),
             EXAMPLE, BINARY, TOP, CRD, ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(path): base.sha(path) for path in files}
    report = {'schema_version': 1, 'kind': 'popc-molecular-compatibility', 'status': 'incomplete',
              'input_sha256': pins, 'failure': None,
              'limits': {'wall_seconds': 120, 'address_space_bytes': 2*1024**3},
              'limitations': 'One cropped POPC engineering step; no independent pressure, GPU, ensemble or membrane validation.'}
    try:
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        bounded.TIMEOUT = 120
        with tempfile.TemporaryDirectory(prefix='gumol-popc-molecular-') as name:
            stdout, stderr = Path(name)/'stdout.txt', Path(name)/'stderr.txt'
            run = bounded.bounded([str(BINARY), str(TOP), str(CRD)], stdout, stderr, env)
            report['run'] = run
            report['stderr'] = stderr.read_text(errors='replace')[-10000:]
            output = stdout.read_text(errors='replace')
            if run['exit_code'] != 0 or run['timed_out']:
                raise ValueError(f'diagnostic exit={run["exit_code"]}, timeout={run["timed_out"]}')
            result = json.loads(output)
            if (result.get('schema_version') != 1 or result.get('atoms') != 8273 or
                result.get('constraints', 0) <= 0 or result.get('completed_steps') != 1):
                raise ValueError('invalid result identity or incomplete step')
            scalars = [result['initial_energy_kj_mol'], result['initial_max_force_kj_mol_nm'],
                       *result['pressure_bar'], *result['scale'], *result['cell_nm']]
            if (len(result['pressure_bar']) != 3 or len(result['scale']) != 3 or len(result['cell_nm']) != 3 or
                not all(math.isfinite(value) for value in scalars) or
                any(value <= 0 for value in (*result['scale'], *result['cell_nm']))):
                raise ValueError('nonfinite or invalid result')
            report['result'] = result
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input or executable changed during calculation')
        report['status'] = 'passed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'run': report.get('run'), 'result': report.get('result')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
