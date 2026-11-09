#!/usr/bin/env python3
"""Portable, bounded Phase 2 preparation and constraint-history verification.

Use the pinned preparation Python environment for preflight/prepare-water.
verify-history needs only the standard library. Each preparation is a new
attempt; failures and historical research results are never overwritten.
"""
import argparse
import ctypes
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
PROFILE = ROOT / 'docs/study-readiness/phase-02-validation-profile-v1.json'


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'duplicate JSON key: {key}')
        result[key] = value
    return result


def load_json(text):
    def invalid(value):
        raise ValueError(f'nonfinite JSON constant: {value}')
    return json.loads(text, object_pairs_hook=unique_object, parse_constant=invalid)


def number(value, name, lower=0., upper=math.inf):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not lower <= value <= upper:
        raise ValueError(f'invalid {name}: {value}')
    return value


def integer(value, name):
    if type(value) is not int or not 0 <= value <= 2**64 - 1:
        raise ValueError(f'invalid {name}: {value}')
    return value


def verify_history(path, expected_steps=None):
    """Stream and validate the complete v1 history, rejecting partial attempts."""
    with Path(path).open() as stream:
        header = load_json(next(stream, ''))
        if not isinstance(header, dict) or type(header.get('schema_version')) is not int or header['schema_version'] != 1 or header.get('kind') != 'constraint-history':
            raise ValueError('unsupported constraint history header')
        if header.get('distance_unit') != 'angstrom':
            raise ValueError('unsupported target distance unit')
        initial = integer(header.get('initial_step'), 'initial step')
        atoms = integer(header.get('atoms'), 'atom count')
        count = integer(header.get('constraint_count'), 'constraint count')
        tolerance = number(header.get('relative_tolerance'), 'tolerance')
        if count == 0 or tolerance != 1e-4:
            raise ValueError('history must use active constraints and the approved tolerance')
        targets = header.get('targets')
        if not isinstance(targets, list) or len(targets) != count:
            raise ValueError('constraint target count differs')
        previous = None
        for target in targets:
            if not isinstance(target, list) or len(target) != 3:
                raise ValueError('invalid target shape')
            i, j = integer(target[0], 'atom index'), integer(target[1], 'atom index')
            if not i < j < atoms or (previous is not None and (i, j) <= previous):
                raise ValueError('targets must be unique ordered atom pairs')
            if number(target[2], 'target distance') <= 0:
                raise ValueError('target distance must be positive')
            previous = (i, j)
        maximum = number(header.get('initial_maximum_relative_error'), 'initial error', upper=tolerance)
        last, rows, ended = initial, 0, False
        for line in stream:
            row = load_json(line)
            if ended or not isinstance(row, dict):
                raise ValueError('data after end or invalid record')
            if row.get('kind') == 'step':
                step = integer(row.get('step'), 'step')
                if step != last + 1 or type(row.get('constraint_count')) is not int or row['constraint_count'] != count:
                    raise ValueError('missing, duplicate, reordered step or changed constraint count')
                maximum = max(maximum, number(row.get('maximum_relative_error'), 'distance error', upper=tolerance))
                last, rows = step, rows + 1
            elif row.get('kind') == 'end':
                if integer(row.get('final_step'), 'final step') != last or integer(row.get('completed_steps'), 'completed steps') != rows:
                    raise ValueError('end record does not match history')
                ended = True
            else:
                raise ValueError('unknown constraint history record')
        if not ended or (expected_steps is not None and rows != expected_steps):
            raise ValueError('history is incomplete or differs from the requested run length')
    return {'status': 'passed', 'completed_steps': rows, 'constraint_count': count,
            'maximum_relative_error': maximum, 'sha256': sha(path)}


def write_json(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())


def snapshot_sources(files, output):
    """Retain the actual source/executable bytes, not just unresolvable hashes."""
    pins = {}
    for path in files:
        path = Path(path)
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        archived = output / 'sources' / digest / path.name
        archived.parent.mkdir(parents=True, exist_ok=True)
        if not archived.exists():
            with archived.open('xb') as stream:
                stream.write(data)
        if sha(archived) != digest or sha(path) != digest:
            raise ValueError(f'source changed while archiving: {path}')
        pins[str(path)] = digest
    return pins


def run(command):
    result = subprocess.run(command, text=True, capture_output=True, timeout=60, check=False)
    if result.returncode:
        raise ValueError(f'{command[0]} failed: {result.stderr.strip()}')
    return result.stdout + result.stderr


def versions(profile):
    actual = {key: importlib.metadata.version(key) for key in ('openmm', 'parmed', 'numpy')}
    for key, value in actual.items():
        if value != profile['reference_versions'][key]:
            raise ValueError(f'{key} version {value} differs from pinned {profile["reference_versions"][key]}')
    return actual


def preflight(args, profile):
    report = {'packages': versions(profile), 'python': sys.version,
              'gromacs_version_output': run([str(args.gmx), '--version']),
              'gromacs_launcher_sha256': sha(args.gmx),
              'rustc': run(['rustc', '--version']), 'cargo': run(['cargo', '--version']),
              'available_disk_bytes': __import__('shutil').disk_usage(ROOT).free}
    if f'GROMACS version:     {profile["reference_versions"]["gromacs"]}' not in report['gromacs_version_output'] or 'Precision:           double' not in report['gromacs_version_output']:
        raise ValueError('GROMACS version or double precision differs')
    if args.nvrtc:
        library = ctypes.CDLL(str(args.nvrtc.resolve()))
        major, minor, count = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        for function, arguments in [(library.nvrtcVersion, (ctypes.byref(major), ctypes.byref(minor))),
                                    (library.nvrtcGetNumSupportedArchs, (ctypes.byref(count),))]:
            if function(*arguments) != 0:
                raise ValueError('NVRTC query failed')
        if not 0 < count.value < 100:
            raise ValueError('invalid NVRTC architecture count')
        archs = (ctypes.c_int * count.value)()
        if library.nvrtcGetSupportedArchs(archs) != 0:
            raise ValueError('NVRTC architecture query failed')
        gpu = run(['nvidia-smi', '--query-gpu=name,memory.total,driver_version,compute_cap', '--format=csv,noheader'])
        for row in gpu.strip().splitlines():
            capability = int(round(float(row.rsplit(',', 1)[1]) * 10))
            if capability not in archs:
                raise ValueError(f'NVRTC does not support GPU architecture {capability}')
        report.update({'gpu': gpu.strip(), 'nvrtc_version': [major.value, minor.value],
                       'nvrtc_sha256': sha(args.nvrtc), 'nvrtc_supported_architectures': list(archs)})
    report['status'] = 'environment-ready'
    report['qualification'] = 'Tool availability only; numerical/device execution checks remain required'
    return report


def prepare_water(args, profile):
    import numpy as np
    import openmm as mm
    from openmm import app, unit
    import parmed

    sys.path.insert(0, str(ROOT / 'research-results/20261030-sod3-cxcr4'))
    from build_tip3p_trajectory_fixture import snapshot
    from rigid_water_constraints import ensure_rigid_water

    config = profile['water_fixture']
    packages = versions(profile)
    ff = app.ForceField(config['force_field_xml'])
    xml = Path(app.__file__).resolve().parent / 'data' / config['force_field_xml']
    modeller = app.Modeller(app.Topology(), [] * unit.nanometer)
    modeller.addSolvent(ff, boxSize=mm.Vec3(*([config['box_nm']] * 3)) * unit.nanometer)
    topology = modeller.topology
    atoms, residues = list(topology.atoms()), list(topology.residues())
    if len(atoms) != config['atoms'] or len(residues) != config['waters'] or any(
            [a.element.symbol for a in residue.atoms()] != ['O', 'H', 'H'] for residue in residues):
        raise ValueError('unexpected TIP3P identity or atom ordering')
    system = ff.createSystem(topology, nonbondedMethod=app.Ewald,
                             nonbondedCutoff=config['cutoff_nm'] * unit.nanometer,
                             ewaldErrorTolerance=config['reference_ewald_accuracy'],
                             rigidWater=True, flexibleConstraints=True, removeCMMotion=False)
    if system.getNumConstraints() != config['constraints']:
        raise ValueError('XML rigid-water constraint count differs')
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setUseDispersionCorrection(config['dispersion_correction'])
    nb.setUseSwitchingFunction(config['switching'])
    integrator = mm.VerletIntegrator(.001 * unit.picoseconds)
    integrator.setConstraintTolerance(1e-10)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(modeller.positions)
    context.applyConstraints(1e-10)
    before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    start = time.monotonic()
    mm.LocalEnergyMinimizer.minimize(context, config['minimization_tolerance_kj_mol_nm'],
                                   config['minimization_max_iterations'])
    state = context.getState(getEnergy=True, getPositions=True, getForces=True)
    elapsed = time.monotonic() - start
    positions = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    after = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    if not np.isfinite(positions).all() or not np.isfinite(forces).all() or not math.isfinite(before) or not math.isfinite(after) or after >= before:
        raise ValueError('minimization produced invalid data or did not decrease energy')
    # Independently project each water's raw forces onto its constraint tangent
    # space; reaction forces along rigid bonds do not measure minimizer residual.
    tangent = forces.copy()
    box = np.array([config['box_nm']] * 3)
    for water in range(config['waters']):
        ids = slice(3 * water, 3 * water + 3)
        q = positions[ids]
        jacobian = np.zeros((3, 9))
        for row, (a, b) in enumerate(((0, 1), (0, 2), (1, 2))):
            delta = q[a] - q[b]
            delta -= box * np.rint(delta / box)
            delta /= np.linalg.norm(delta)
            jacobian[row, 3*a:3*a+3] = delta
            jacobian[row, 3*b:3*b+3] = -delta
        f = forces[ids].reshape(9)
        tangent[ids] = (f - jacobian.T @ np.linalg.solve(jacobian @ jacobian.T, jacobian @ f)).reshape(3, 3)
    rms = float(np.sqrt(np.mean(tangent**2)))
    if rms > config['maximum_tangent_force_rms_kj_mol_nm']:
        raise ValueError(f'constrained minimizer tangent-force RMS {rms} exceeds the prospective screen')
    # Retain flexible bonded parameters in the exported Amber topology. Constraints
    # are independently reconstructed from these targets in both engines.
    flexible = ff.createSystem(topology, nonbondedMethod=app.NoCutoff, rigidWater=False,
                              constraints=None, removeCMMotion=False)
    structure = parmed.openmm.load_topology(topology, flexible, xyz=state.getPositions())
    structure.box = [config['box_nm'] * 10] * 3 + [90., 90., 90.]
    top, crd, pdb = (args.output / name for name in ('tip3p.prmtop', 'tip3p.inpcrd', 'tip3p.pdb'))
    structure.save(str(top))
    structure.save(str(crd))
    with pdb.open('x') as stream:
        app.PDBFile.writeFile(topology, state.getPositions(), stream, keepIds=True)
    amber_top, amber_crd = app.AmberPrmtopFile(str(top)), app.AmberInpcrdFile(str(crd))
    converted = amber_top.createSystem(nonbondedMethod=app.NoCutoff, rigidWater=False,
                                     constraints=None, removeCMMotion=False)
    expected, exceptions = snapshot(flexible)
    actual, converted_exceptions = snapshot(converted)
    if expected.shape != actual.shape or not np.allclose(expected[:, [0, 1, 3]], actual[:, [0, 1, 3]], rtol=0, atol=1e-8):
        raise ValueError('export changed masses, charges or epsilon')
    active = expected[:, 3] > 0
    if not np.allclose(expected[active, 2], actual[active, 2], rtol=0, atol=1e-8) or exceptions != converted_exceptions:
        raise ValueError('export changed active LJ parameters or exclusions')
    constrained = amber_top.createSystem(nonbondedMethod=app.NoCutoff, constraints=app.HBonds,
                                        rigidWater=True, flexibleConstraints=True, removeCMMotion=False)
    water_audit, _ = ensure_rigid_water(constrained, amber_top.topology)
    if constrained.getNumConstraints() != config['constraints']:
        raise ValueError('exported rigid-water constraint count differs')
    saved = np.asarray(amber_crd.positions.value_in_unit(unit.nanometer))
    maximum = 0.
    expected_targets = {}
    for i in range(system.getNumConstraints()):
        a, b, target = system.getConstraintParameters(i)
        expected_targets[tuple(sorted((int(a), int(b))))] = target.value_in_unit(unit.nanometer)
    for i in range(constrained.getNumConstraints()):
        a, b, target = constrained.getConstraintParameters(i)
        distance = target.value_in_unit(unit.nanometer)
        if abs(distance - expected_targets.pop(tuple(sorted((int(a), int(b)))))) > 1e-8:
            raise ValueError('exported constraint target differs')
        delta = saved[a] - saved[b]
        delta -= box * np.rint(delta / box)
        maximum = max(maximum, abs(float(np.linalg.norm(delta)) / distance - 1))
    if expected_targets or maximum > profile['approved_engineering_limits']['constraint_relative_distance']:
        raise ValueError('serialized rigid-water geometry failed')
    for vectors in (amber_top.topology.getPeriodicBoxVectors(), amber_crd.boxVectors):
        if vectors is None or not np.allclose(vectors.value_in_unit(unit.nanometer), np.diag(box), rtol=0, atol=1e-7):
            raise ValueError('exported periodic cell differs')
    return {'status': 'prepared-engineering-fixture', 'packages': packages,
            'atoms': len(atoms), 'waters': len(residues), 'constraints': constrained.getNumConstraints(),
            'rigid_water_audit': water_audit, 'maximum_serialized_constraint_error': maximum,
            'energy_before_kj_mol': before, 'energy_after_kj_mol': after,
            'tangent_force_component_rms_kj_mol_nm': rms, 'minimization_seconds': elapsed,
            'force_field_xml_sha256': sha(xml), 'output_sha256': {p.name: sha(p) for p in (top, crd, pdb)},
            'qualification': 'Fresh minimized fixture, not equilibrated water or membrane validation'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    history = commands.add_parser('verify-history')
    history.add_argument('path', type=Path)
    history.add_argument('--expected-steps', type=int, required=True)
    for name in ('preflight', 'prepare-water'):
        command = commands.add_parser(name)
        command.add_argument('--profile', type=Path, default=PROFILE)
        command.add_argument('--output', type=Path, required=True)
        if name == 'preflight':
            command.add_argument('--gmx', type=Path, required=True)
            command.add_argument('--nvrtc', type=Path)
    args = parser.parse_args()
    if args.command == 'verify-history':
        if args.expected_steps < 0:
            parser.error('expected steps must be non-negative')
        result = verify_history(args.path, args.expected_steps)
    else:
        profile = load_json(args.profile.read_text())
        if profile.get('schema_version') != 1 or profile.get('status') != 'engineering-candidate':
            raise ValueError('unsupported or unqualified validation profile')
        args.output.mkdir(parents=True, exist_ok=False)
        result = {'schema_version': 1, 'status': 'failed', 'failure': None,
                  'profile_sha256': sha(args.profile), 'script_sha256': sha(__file__),
                  'source_commit': run(['git', '-C', str(ROOT), 'rev-parse', 'HEAD']).strip(),
                  'tracked_diff_sha256': hashlib.sha256(run(['git', '-C', str(ROOT), 'diff', '--binary']).encode()).hexdigest()}
        try:
            result.update(preflight(args, profile) if args.command == 'preflight' else prepare_water(args, profile))
        except Exception as error:
            result['failure'] = str(error)
        write_json(args.output / 'manifest.json', result)
    print(json.dumps(result, allow_nan=False))
    if result['status'] == 'failed':
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
