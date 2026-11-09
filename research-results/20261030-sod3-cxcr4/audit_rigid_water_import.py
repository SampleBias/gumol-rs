#!/usr/bin/env python3
"""Audit OpenMM Amber water constraints against the Gumol constraint count."""
import json
from pathlib import Path
import sys

import numpy as np
from openmm import app, unit

import rigid_water_constraints as rigid
import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
SOURCE = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108'
CRD = ROOT/'dev_archive/generated/walp23-popc-preparation-longer-followup-20261108/candidate.inpcrd'
PROTOCOL = GATE/'RIGID_WATER_IMPORT_AUDIT_PROTOCOL.md'
FAIL = GATE/'full-popc-gpu-pressure-20261109.json'
RESTART = GATE/'walp23-popc-longer-restart-check.json'
BINARY = ROOT/'target/release/examples/phase2_constraint_inventory'
OUT = ROOT/'dev_archive/generated/rigid-water-audit-serialization-followup-20261109'
REPORT = GATE/'rigid-water-audit-serialization-followup-20261109.json'
FOLLOWUP = GATE/'RIGID_WATER_AUDIT_SERIALIZATION_FOLLOWUP.md'
CASES = {'popc': (bounded.AMBER, bounded.CRD, 32512, 5120, 20736, 25856),
         'walp23-popc': (SOURCE/'walp23-popc.prmtop', CRD, 30976, 5109, 19758, 24867)}


def worker(name):
    top_path, crd_path, atoms, waters, before, after = CASES[name]
    top = app.AmberPrmtopFile(str(top_path))
    restart = app.AmberInpcrdFile(str(crd_path))
    system = top.createSystem(nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                              rigidWater=True, removeCMMotion=False)
    if system.getNumParticles() != atoms or system.getNumConstraints() != before:
        raise ValueError('unexpected uncorrected system size or constraint count')
    info, hh = rigid.ensure_rigid_water(system, top.topology)
    if info != {'waters': waters, 'added_hh_constraints': waters, 'total_constraints': after}:
        raise ValueError(f'water constraint membership differs: {info}')
    second, _ = rigid.ensure_rigid_water(system, top.topology)
    if second['added_hh_constraints'] != 0 or second['total_constraints'] != after:
        raise ValueError('water constraint construction is not idempotent')
    xyz = np.asarray(restart.positions.value_in_unit(unit.nanometer))
    box = np.diag(np.asarray(restart.boxVectors.value_in_unit(unit.nanometer)))
    if not np.isfinite(xyz).all() or not np.isfinite(box).all() or np.min(box) <= 0:
        raise ValueError('nonfinite coordinates or invalid box')
    error = []
    for a, b, target in hh:
        d = xyz[a]-xyz[b]
        d -= box*np.rint(d/box)
        error.append(abs(np.linalg.norm(d)/target-1))
    print(json.dumps({'atoms': atoms, 'openmm_initial_constraints': before, **info,
                      'gumol_expected_constraints': after,
                      'max_initial_hh_relative_error': max(error),
                      'initial_hh_over_1e_4': int(sum(e > 1e-4 for e in error))}, allow_nan=False))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite previous audit')
    if json.loads(FAIL.read_text())['status'] != 'failed' or json.loads(RESTART.read_text())['status'] != 'passed':
        raise ValueError('prior failed setup or recorded restart is missing')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), Path(rigid.__file__).resolve(), PROTOCOL, FOLLOWUP, FAIL, RESTART, BINARY,
             ROOT/'examples/phase2_constraint_inventory.rs']
    for top, crd, *_ in CASES.values():
        paths.extend((top, crd))
    pins = {str(p): bounded.sha(p) for p in paths}
    result = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'cases': {}}
    try:
        for name, (top, crd, atoms, _, _, expected) in CASES.items():
            runs = {}
            for label, command in (('openmm', [sys.executable, __file__, 'worker', name]),
                                   ('gumol', [str(BINARY), str(top), str(crd)])):
                run = bounded.run(command, OUT, f'{name}-{label}')
                if run['exit_code'] != 0 or run['timed_out']:
                    raise ValueError(f'{name}/{label} failed: {(OUT/f"{name}-{label}.stderr").read_text()[-1500:]}')
                runs[label] = {'run': run, 'value': json.loads((OUT/f'{name}-{label}.stdout').read_text())}
            if runs['gumol']['value']['atoms'] != atoms or runs['gumol']['value']['constraints'] != expected:
                raise ValueError(f'{name} Gumol constraint count differs')
            result['cases'][name] = runs
        if any(bounded.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during audit')
        result['status'] = 'passed'
    except Exception as error:
        result['failure'] = str(error)
    REPORT.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': result['status'], 'failure': result['failure'],
                      'cases': {k: {t: d['value'] for t, d in v.items()} for k, v in result['cases'].items()}}))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'worker':
        worker(sys.argv[2])
    else:
        main()
