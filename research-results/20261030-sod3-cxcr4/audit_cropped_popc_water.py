#!/usr/bin/env python3
"""Audit the water-constraint omission in three retained cropped POPC states."""
import json
from pathlib import Path
import sys

import numpy as np
from openmm import app, unit

import rigid_water_constraints as rigid
import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
ARCHIVE = ROOT/'dev_archive/generated/ewald-revised-rule-20261108/gumol-ewald-unseen-states-20261108'
BINARY = ROOT/'target/release/examples/phase2_constraint_inventory'
PROTOCOL = GATE/'CROPPED_POPC_RIGID_WATER_AUDIT_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/cropped-popc-water-audit-20261109'
REPORT = GATE/'cropped-popc-water-audit-20261109.json'
SEEDS = (13061, 13079, 13093)


def inputs(seed):
    return ARCHIVE/str(seed)/'popc-smoke.prmtop', ARCHIVE/str(seed)/'popc-smoke.inpcrd'


def worker(seed):
    top_path, crd_path = inputs(seed)
    top, restart = app.AmberPrmtopFile(str(top_path)), app.AmberInpcrdFile(str(crd_path))
    system = top.createSystem(nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                              rigidWater=True, removeCMMotion=False)
    before = system.getNumConstraints()
    water, pairs = rigid.ensure_rigid_water(system, top.topology)
    if before != 5266 or water != {'waters': 1239, 'added_hh_constraints': 1239, 'total_constraints': 6505}:
        raise ValueError(f'unexpected imported water constraints: before={before}, water={water}')
    xyz = np.asarray(restart.positions.value_in_unit(unit.nanometer))
    box = np.diag(np.asarray(restart.boxVectors.value_in_unit(unit.nanometer)))
    if xyz.shape != (8273, 3) or not np.isfinite(xyz).all() or np.min(box) <= 0:
        raise ValueError('invalid state coordinates or box')
    errors = []
    for a, b, target in pairs:
        delta = xyz[a]-xyz[b]
        delta -= box*np.rint(delta/box)
        errors.append(abs(np.linalg.norm(delta)/target-1))
    print(json.dumps({'atoms': len(xyz), 'initial_constraints': before, **water,
                      'max_hh_relative_error': float(max(errors)),
                      'hh_over_1e_4': int(sum(x > 1e-4 for x in errors))}, allow_nan=False))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior audit')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), Path(rigid.__file__).resolve(), PROTOCOL, BINARY,
             ROOT/'examples/phase2_constraint_inventory.rs']
    for seed in SEEDS:
        paths.extend(inputs(seed))
    pins = {str(p): bounded.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'input_sha256': pins, 'failure': None, 'cases': {}}
    try:
        for seed in SEEDS:
            top, crd = inputs(seed)
            values = {}
            for label, command in (('openmm', [sys.executable, str(Path(__file__).resolve()), 'worker', str(seed)]),
                                   ('gumol', [str(BINARY), str(top), str(crd)])):
                run = bounded.run(command, OUT, f'{seed}-{label}')
                if run['exit_code'] != 0 or run['timed_out']:
                    raise ValueError(f'{seed}/{label} failed: {(OUT/f"{seed}-{label}.stderr").read_text()[-1200:]}')
                values[label] = {'run': run, 'value': json.loads((OUT/f'{seed}-{label}.stdout').read_text())}
            if values['gumol']['value']['constraints'] != 6505 or values['gumol']['value']['atoms'] != 8273:
                raise ValueError(f'Gumol constraint count differs for {seed}')
            report['cases'][str(seed)] = values
        if any(bounded.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during audit')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'cases': {k: {a: b['value'] for a, b in v.items()} for k, v in report['cases'].items()}}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    worker(int(sys.argv[2])) if len(sys.argv) == 3 and sys.argv[1] == 'worker' else main()
