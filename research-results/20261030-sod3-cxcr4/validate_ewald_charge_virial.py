#!/usr/bin/env python3
"""Prospective static charged Ewald energy, force and diagonal virial check."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
import openmm as mm
from openmm import unit

import validate_reciprocal_rule as base
from validate_ewald_axis_permutations import COULOMB

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL = GATE / 'EWALD_CHARGE_VIRIAL_PROTOCOL.md'
REPORT = GATE / 'ewald-charge-virial.json'
SOURCE = Path('/tmp/gumol-phase2-charge-virial-20261108')
BINARY = Path('/tmp/gumol-phase2-charge-virial-target/release/examples/phase2_ewald_virial')
ARCHIVE = ROOT / 'dev_archive/generated/ewald-revised-rule-20261108/revised-source'
BOXES = ((37., 46., 92.), (44., 59., 67.))
CHARGES = ((.9, -.9, .5, -.5, .2, -.2), (.9, -.9, .5, -.5, .2, .3))
STEPS = (1e-4, 5e-5)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference(xyz, box, charges, tolerance):
    system = mm.System()
    for _ in charges:
        system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10, 0, 0),
                                       mm.Vec3(0, box[1]/10, 0),
                                       mm.Vec3(0, 0, box[2]/10))
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(1 * unit.nanometer)
    force.setEwaldErrorTolerance(tolerance)
    force.setUseDispersionCorrection(False)
    for q in charges:
        force.addParticle(float(q), .3, 0.)
    system.addForce(force)
    integrator = mm.VerletIntegrator(.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(xyz / 10 * unit.nanometer)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    return float(energy), np.asarray(forces)


def strain(xyz, box, axis, amount):
    scale = np.ones(3)
    scale[axis] += amount
    return xyz * scale, box * scale


def pair_membership(xyz, box):
    inside = []
    for i in range(len(xyz)):
        for j in range(i):
            delta = xyz[i] - xyz[j]
            delta -= box * np.rint(delta / box)
            inside.append(float(np.linalg.norm(delta)) < 10.)
    return inside


def parse_probe(stdout, stderr):
    lines = stdout.splitlines()
    match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)\b', stderr)
    if len(lines) != 10 or not match:
        raise ValueError('missing probe output or parameters')
    energy = lines[0].split()
    force_rows = [row.split() for row in lines[1:7]]
    virial_rows = [row.split() for row in lines[7:10]]
    if energy[0] != 'energy' or len(energy) != 2 or any(
        len(row) != 4 or row[0] != 'force' for row in force_rows
    ) or any(len(row) != 4 or row[0] != 'virial' for row in virial_rows):
        raise ValueError('invalid probe labels or shape')
    e = float(energy[1])
    f = np.array([[float(v) for v in row[1:]] for row in force_rows])
    w = np.array([[float(v) for v in row[1:]] for row in virial_rows])
    if not math.isfinite(e) or not np.isfinite(f).all() or not np.isfinite(w).all():
        raise ValueError('nonfinite probe output')
    return e, f, w, float(match.group(1)), int(match.group(2))


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    core = Path('gumol-core/src/energy/global/ewald.rs')
    example = Path('examples/phase2_ewald_virial.rs')
    if sha(SOURCE/core) != sha(ARCHIVE/core) or sha(SOURCE/example) != sha(ROOT/example):
        raise ValueError('candidate source differs from archived research source or diagnostic')
    paths = [BINARY, SOURCE/core, ROOT/example, PROTOCOL, Path(__file__).resolve(),
             Path(base.__file__).resolve(), ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
             ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py']
    pins = {str(p): sha(p) for p in paths}
    report = {'schema_version': 1, 'kind': 'charged-ewald-diagonal-virial',
              'status': 'incomplete', 'input_sha256': pins,
              'openmm_version': mm.version.version, 'cases': [], 'failure': None,
              'limitations': 'Reused synthetic geometry, static direct Ewald, diagonal virial only; no production validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-charge-virial-') as temp:
            for box_values in BOXES:
                box = np.asarray(box_values)
                xyz = np.round(base.frame(box, 0), 7)
                for charges_values in CHARGES:
                    charges = np.asarray(charges_values)
                    base.CHARGES = charges
                    top = Path(temp) / 'fixture.prmtop'
                    crd = Path(temp) / 'fixture.inpcrd'
                    top.write_text(base.topology())
                    crd.write_text(base.coordinates(xyz, box))
                    result = subprocess.run([str(BINARY), str(top), str(crd), '1e-5'],
                                            capture_output=True, text=True, env=env,
                                            timeout=60, check=True)
                    e, f, w, alpha, kmax = parse_probe(result.stdout, result.stderr)
                    ref_e, ref_f = reference(xyz, box, charges, 1e-10)
                    ref_e9, _ = reference(xyz, box, charges, 1e-9)
                    ref_w = []
                    convergences = [abs(ref_e9 - ref_e)]
                    steps_difference = []
                    for axis in range(3):
                        derivatives = []
                        for h in STEPS:
                            energies = []
                            for sign in (1, -1):
                                strained_xyz, strained_box = strain(xyz, box, axis, sign*h)
                                if pair_membership(strained_xyz, strained_box) != pair_membership(xyz, box):
                                    raise ValueError('a pair crossed the real-space cutoff')
                                e10, _ = reference(strained_xyz, strained_box, charges, 1e-10)
                                e9, _ = reference(strained_xyz, strained_box, charges, 1e-9)
                                convergences.append(abs(e10 - e9))
                                energies.append(e10)
                            derivatives.append(-(energies[0] - energies[1])/(2*h))
                        ref_w.append(derivatives[1])
                        steps_difference.append(abs(derivatives[1] - derivatives[0]))
                    ref_w = np.asarray(ref_w)
                    energy_delta = e-ref_e
                    force_delta = f-ref_f
                    virial_delta = np.diag(w)-ref_w
                    background = -COULOMB * math.pi * float(sum(charges)**2) / (2*alpha**2*np.prod(box))
                    checks = {'reference_energy_converged': max(convergences) < 1e-7,
                              'strain_step_converged': max(steps_difference) < 1e-4,
                              'energy': abs(energy_delta) <= .01 + 1e-5*abs(ref_e),
                              'forces': bool(np.all(np.abs(force_delta) <= .01 + 1e-4*np.abs(ref_f))),
                              'virial_diagonal': bool(np.all(np.abs(virial_delta) <= .01 + 1e-4*np.abs(ref_w)))}
                    report['cases'].append({'box_angstrom': box.tolist(), 'charges_e': charges.tolist(),
                        'net_charge_e': float(sum(charges)), 'coordinates_angstrom': xyz.tolist(),
                        'topology_sha256': sha(top), 'coordinates_sha256': sha(crd),
                        'alpha_per_angstrom': alpha, 'kmax': kmax,
                        'energy_kj_mol': e, 'reference_energy_kj_mol': ref_e,
                        'forces_kj_mol_nm': f.tolist(), 'reference_forces_kj_mol_nm': ref_f.tolist(),
                        'virial_kj_mol': w.tolist(), 'reference_diagonal_virial_kj_mol': ref_w.tolist(),
                        'energy_delta_kj_mol': energy_delta, 'force_delta_kj_mol_nm': force_delta.tolist(),
                        'diagonal_virial_delta_kj_mol': virial_delta.tolist(),
                        'max_reference_energy_difference_kj_mol': max(convergences),
                        'strain_step_differences_kj_mol': steps_difference,
                        'background_energy_kj_mol_posthoc': background,
                        'background_expected_candidate_minus_reference_kj_mol_posthoc': -background,
                        'checks': checks, 'passed': all(checks.values())})
        if len(report['cases']) != 4 or any(sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'cases': [{k: c[k] for k in ('box_angstrom', 'net_charge_e', 'checks',
                                'energy_delta_kj_mol', 'diagonal_virial_delta_kj_mol',
                                'background_energy_kj_mol_posthoc')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
