#!/usr/bin/env python3
"""Run and independently read back the corrected POPC engineering fixture."""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
from openmm import app, unit

import rigid_water_constraints as rigid
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
SCRIPT = ROOT/'research-results/20261030-sod3-cxcr4/prepare_popc_smoke_patch.py'
PROTOCOL = GATE/'POPC_PREPARATION_RIGID_WATER_FIX_PROTOCOL.md'
AUDIT = GATE/'cropped-popc-water-audit-20261109.json'
OUT = ROOT/'dev_archive/generated/popc-rigid-preparation-fix-20261109'
REPORT = GATE/'popc-rigid-preparation-fix-20261109.json'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior fixture')
    if json.loads(AUDIT.read_text())['status'] != 'passed':
        raise ValueError('missing cropped water audit')
    paths = [Path(__file__).resolve(), Path(rigid.__file__).resolve(), SCRIPT, PROTOCOL, AUDIT, base.AMBER, base.CRD]
    pins = {str(p): base.sha(p) for p in paths}
    OUT.mkdir(parents=True)
    output = OUT/'fixture'
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins}
    try:
        command = [sys.executable, str(SCRIPT), str(base.AMBER), str(base.CRD), str(output),
                   '--topology-sha256', pins[str(base.AMBER)], '--coordinates-sha256', pins[str(base.CRD)]]
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        start = time.monotonic()
        with (OUT/'stdout.txt').open('xb') as stdout, (OUT/'stderr.txt').open('xb') as stderr:
            process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=stdout, stderr=stderr,
                                       stdin=subprocess.DEVNULL, preexec_fn=limit)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 300:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(OUT/'stdout.txt'),
                         'stderr_sha256': base.sha(OUT/'stderr.txt')}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'fixture preparation failed: {(OUT/"stderr.txt").read_text(errors="replace")[-1500:]}')
        fixture = json.loads((output/'fixture.json').read_text())
        top_path, crd_path = output/'popc-smoke.prmtop', output/'popc-smoke.inpcrd'
        if (fixture['status'] != 'prepared' or fixture['atoms'] != 8273 or fixture['waters'] != 1239 or
                base.sha(top_path) != fixture['topology_sha256'] or base.sha(crd_path) != fixture['coordinates_sha256'] or
                fixture['minimization']['water_constraints'] != {'waters': 1239, 'added_hh_constraints': 1239, 'total_constraints': 6505}):
            raise ValueError('fixture identity or constraint inventory differs')
        amber, restart = app.AmberPrmtopFile(str(top_path)), app.AmberInpcrdFile(str(crd_path))
        system = amber.createSystem(nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                                    rigidWater=True, removeCMMotion=False)
        water, _ = rigid.ensure_rigid_water(system, amber.topology)
        if water != {'waters': 1239, 'added_hh_constraints': 1239, 'total_constraints': 6505}:
            raise ValueError('independent constraint reconstruction differs')
        xyz = np.asarray(restart.positions.value_in_unit(unit.nanometer))
        box = np.diag(np.asarray(restart.boxVectors.value_in_unit(unit.nanometer)))
        if xyz.shape != (8273, 3) or not np.isfinite(xyz).all() or np.min(box) <= 0:
            raise ValueError('invalid serialized coordinates or box')
        error = 0.
        for i in range(system.getNumConstraints()):
            a, b, target = system.getConstraintParameters(i)
            delta = xyz[a]-xyz[b]
            delta -= box*np.rint(delta/box)
            error = max(error, abs(np.linalg.norm(delta)/target.value_in_unit(unit.nanometer)-1))
        report['independent_readback'] = {'constraints': system.getNumConstraints(), 'maximum_relative_error': error}
        if error > 1e-4:
            raise ValueError('serialized geometry exceeds constraint limit')
        report['fixture'] = {k: fixture[k] for k in ('atoms', 'lipids', 'waters', 'minimization',
                             'topology_sha256', 'coordinates_sha256')}
        report['fixture_json_sha256'] = base.sha(output/'fixture.json')
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during preparation')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'run', 'fixture', 'independent_readback')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
