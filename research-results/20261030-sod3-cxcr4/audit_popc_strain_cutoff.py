#!/usr/bin/env python3
"""Audit cutoff crossings before finite-strain POPC virial comparisons."""
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

import validate_ewald_charge_virial as base

GATE = base.GATE
PROTOCOL = GATE/'POPC_STRAIN_CUTOFF_AUDIT_PROTOCOL.md'
REPORT = GATE/'popc-strain-cutoff-audit.json'
PRIOR = GATE/'pme-amber-popc-reference.json'
FIXTURE = base.ROOT/'dev_archive/generated/ewald-revised-rule-20261108/gumol-ewald-unseen-states-20261108/13061'
TOP, CRD = FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd'
STEPS = (1e-4, 5e-5)


def crossing(displacement, axis, step):
    plus = displacement.copy()
    minus = displacement.copy()
    plus[:, axis] *= 1+step
    minus[:, axis] *= 1-step
    return (np.linalg.norm(plus, axis=1) < 10.) != (np.linalg.norm(minus, axis=1) < 10.)


def scalar_crossing(displacement, axis, step):
    plus, minus = list(displacement), list(displacement)
    plus[axis] *= 1+step
    minus[axis] *= 1-step
    return (math.sqrt(sum(v*v for v in plus)) < 10.) != (math.sqrt(sum(v*v for v in minus)) < 10.)


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    previous = json.loads(PRIOR.read_text())
    if previous['status'] != 'passed' or any(
            previous['input_sha256'].get(str(p)) != base.sha(p) for p in (TOP, CRD)):
        raise ValueError('fixture does not match preceding POPC comparison')
    paths = [TOP, CRD, PRIOR, PROTOCOL, Path(__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    amber = app.AmberPrmtopFile(str(TOP))
    restart = app.AmberInpcrdFile(str(CRD))
    xyz = np.asarray(restart.positions.value_in_unit(unit.angstrom))
    box = np.asarray([v[i].value_in_unit(unit.angstrom) for i, v in enumerate(restart.boxVectors)])
    if xyz.shape != (8273, 3) or not np.isfinite(xyz).all() or not np.isfinite(box).all() or np.any(box <= 20):
        raise ValueError('invalid fixture geometry')
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    nonbonded = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise ValueError('expected one nonbonded force')
    nb = nonbonded[0]
    particles = [nb.getParticleParameters(i) for i in range(len(xyz))]
    charges = np.array([q.value_in_unit(unit.elementary_charge) for q, _, _ in particles])
    eps = np.array([e.value_in_unit(unit.kilojoule_per_mole) for _, _, e in particles])
    exceptions = set()
    for k in range(nb.getNumExceptions()):
        i, j, _, _, _ = nb.getExceptionParameters(k)
        exceptions.add((min(i, j), max(i, j)))
    if not np.isfinite(charges).all() or not np.isfinite(eps).all() or np.any(eps < 0):
        raise ValueError('invalid nonbonded parameters')
    counts = {(step, axis): {'all_pairs': 0, 'ordinary_active_pairs': 0} for step in STEPS for axis in range(3)}
    minimum = (float('inf'), None)
    scalar_checked = 0
    for i in range(len(xyz)-1):
        indexes = np.arange(i+1, len(xyz))
        delta = xyz[i+1:]-xyz[i]
        delta -= box*np.rint(delta/box)
        distance = np.linalg.norm(delta, axis=1)
        local = int(np.argmin(np.abs(distance-10)))
        gap = float(abs(distance[local]-10))
        if gap < minimum[0]:
            minimum = (gap, {'atoms_zero_based': [i, int(indexes[local])],
                             'distance_angstrom': float(distance[local])})
        active = ((charges[i]*charges[i+1:] != 0) | (eps[i]*eps[i+1:] != 0))
        active &= np.fromiter(((i, int(j)) not in exceptions for j in indexes), dtype=bool, count=len(indexes))
        for step in STEPS:
            for axis in range(3):
                mask = crossing(delta, axis, step)
                counts[(step, axis)]['all_pairs'] += int(np.count_nonzero(mask))
                counts[(step, axis)]['ordinary_active_pairs'] += int(np.count_nonzero(mask & active))
                if i < 50:
                    for offset in np.flatnonzero(mask | (np.abs(distance-10) < .002)):
                        if bool(mask[offset]) != scalar_crossing(delta[offset], axis, step):
                            raise ValueError('vector and scalar crossing predicates disagree')
                        scalar_checked += 1
    if scalar_checked == 0 or any(base.sha(Path(p)) != h for p, h in pins.items()):
        raise ValueError('no scalar controls exercised or inputs changed')
    report = {'schema_version': 1, 'status': 'completed', 'input_sha256': pins,
              'openmm_version': mm.version.version, 'cell_angstrom': box.tolist(),
              'particles': len(xyz), 'exception_pairs': len(exceptions),
              'closest_pair': {'gap_angstrom': minimum[0], **minimum[1]},
              'scalar_near_cutoff_checks': scalar_checked,
              'counts': [{'strain': step, 'axis': axis, **counts[(step, axis)]} for step in STEPS for axis in range(3)],
              'limitations': 'Geometric crossing audit on one reused cropped state; no virial or ensemble validation.'}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
