#!/usr/bin/env python3
"""Prospective, matched-time legacy barostat timing-candidate comparison."""
import argparse
import difflib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_scaled_force_pressure as force_pressure
import validate_phase02_sync_barostat as water

ROOT = bonded.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL = GATE / 'LEGACY_START_SCALE_PROTOCOL.md'
PATCH = GATE / 'legacy-start-scale-experimental.patch'


def mdp(dt):
    value = phase.mdp(dt, 'on')
    for old, new in [('nsteps = 1', 'nsteps = 10'), ('tau-p = 1.25', 'tau-p = 1.3'),
                     ('compressibility = 0.005 0.005', 'compressibility = 0.003 0.003'),
                     ('ref-p = 150 75', 'ref-p = 100 100'), ('rvdw = 1.0', 'rvdw = 0.8'),
                     ('rcoulomb = 1.0', 'rcoulomb = 0.8')]:
        if value.count(old) != 1:
            raise ValueError('unexpected base input')
        value = value.replace(old, new)
    return value


def compare(g, ref, dt):
    if not isinstance(g, dict) or set(g) != {'schema_version', 'dt_fs', 'frames'} or g['schema_version'] != 1 or g['dt_fs'] != dt or len(g['frames']) != 11:
        raise ValueError('invalid Gumol identity')
    shapes = {'position': (11, 13), 'velocity': (11, 13), 'force': (11, 13), 'box': (11, 7), 'pressure': (11, 10)}
    refs = {}
    for key, shape in shapes.items():
        a = np.asarray(ref[key], dtype=float)
        if a.shape != shape or not np.isfinite(a).all() or np.max(np.abs(a[:, 0] - np.arange(11) * dt / 1000)) > 1e-10:
            raise ValueError('invalid reference ' + key)
        refs[key] = a
    if np.any(refs['box'][:, 1:4] <= 0) or np.max(np.abs(refs['box'][:, 4:])) > 1e-12:
        raise ValueError('invalid reference cell')
    fixture = np.asarray([[float(v) for v in line[20:].split()] for line in water.GRO.read_text().splitlines()[2:6]])
    if fixture.shape != (4, 6) or np.max(np.abs(refs['position'][0, 1:] - fixture[:, :3].ravel())) > 1e-9 or np.max(np.abs(refs['box'][0, 1:4] - 3.0)) > 1e-12:
        raise ValueError('reference does not reproduce fixture')
    checks, pressures, scales, impulses = [], [], [], []
    prev_box = None
    for step, frame in enumerate(g['frames']):
        if frame['step'] != step or not math.isfinite(frame['time_ps']) or abs(frame['time_ps'] - step * dt / 1000) > 1e-10:
            raise ValueError('invalid Gumol timestamp')
        arrays = {}
        for key, shape in [('positions_nm', (4, 3)), ('raw_velocities_nm_ps', (4, 3)), ('velocities_nm_ps', (4, 3)), ('forces_kj_mol_nm', (4, 3)), ('box_nm', (3,)), ('uncorrected_stress_bar', (3, 3))]:
            a = np.asarray(frame[key], dtype=float)
            if a.shape != shape or not np.isfinite(a).all():
                raise ValueError('invalid Gumol ' + key)
            arrays[key] = a
        if np.any(arrays['box_nm'] <= 0):
            raise ValueError('nonpositive cell')
        if step == 0 and np.max(np.abs(arrays['raw_velocities_nm_ps'] - fixture[:, 3:])) > 1e-9:
            raise ValueError('Gumol raw velocity differs from fixture')
        pressures.append({'step': step, 'gumol_uncorrected_saved_stress_bar': arrays['uncorrected_stress_bar'].tolist(), 'gromacs_pressure_bar': refs['pressure'][step, 1:].reshape(3, 3).tolist()})
        if step:
            scale = np.asarray(frame['applied_scale'], dtype=float)
            impulse = np.asarray(frame['constraint_impulse'], dtype=float)
            if scale.shape != (3, 3) or impulse.shape != (3, 3) or not np.isfinite(scale).all() or not np.isfinite(impulse).all() or np.any(np.diag(scale) <= 0) or np.max(np.abs(scale - np.diag(np.diag(scale)))) > 1e-12:
                raise ValueError('invalid Gumol trace')
            if np.max(np.abs(np.diag(scale) - arrays['box_nm'] / prev_box)) > 1e-12:
                raise ValueError('applied scale does not match cell')
            scales.append(float(np.max(np.abs(np.diag(scale) - 1))))
            impulses.append(float(np.max(np.abs(impulse))))
        elif frame['applied_scale'] is not None or frame['constraint_impulse'] is not None:
            raise ValueError('unexpected initial diagnostic')
        prev_box = arrays['box_nm']
        for gkey, rkey, limit in [('positions_nm', 'position', 1e-6), ('velocities_nm_ps', 'velocity', 1e-4), ('forces_kj_mol_nm', 'force', 1e-5), ('box_nm', 'box', 1e-6)]:
            for index, (actual, expected) in enumerate(zip(arrays[gkey].ravel(), refs[rkey][step, 1:])):
                error = abs(float(actual - expected))
                checks.append({'step': step, 'quantity': gkey, 'index': index, 'actual': float(actual), 'reference': float(expected), 'error': error, 'limit': limit, 'passed': error <= limit})
    sensitivity = {'initial_max_velocity_nm_ps': float(np.max(np.abs(g['frames'][0]['velocities_nm_ps']))), 'initial_max_force_kj_mol_nm': float(np.max(np.abs(g['frames'][0]['forces_kj_mol_nm']))), 'max_scale_change': max(scales), 'max_position_impulse_virial_kj_mol': max(impulses)}
    if sensitivity['initial_max_velocity_nm_ps'] <= 1e-5 or sensitivity['initial_max_force_kj_mol_nm'] <= 1e-5 or sensitivity['max_scale_change'] <= 1e-6 or sensitivity['max_position_impulse_virial_kj_mol'] <= 1e-8:
        raise ValueError('insensitive fixture')
    return {'status': 'passed' if all(c['passed'] for c in checks) else 'failed', 'checks': checks, 'sensitivity': sensitivity, 'pressure_diagnostic': pressures}


def main():
    p = argparse.ArgumentParser()
    for name in ('baseline', 'candidate', 'gmx', 'work-dir', 'output', 'candidate-source'):
        p.add_argument('--' + name, type=Path, required=True)
    args = p.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith('LD_')}
    env.update(OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
    baseline, candidate, gmx = (x.resolve(strict=True) for x in (args.baseline, args.candidate, args.gmx))
    version = subprocess.check_output([str(gmx), '--version'], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(':', 1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256']
    library = actual.parent.parent / 'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual) != expected or actual.parent.name != 'bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError('reference binary or library mismatch')
    deps = subprocess.check_output(['ldd', str(actual)], env=env, text=True)
    resolved = [line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved) != 1 or Path(resolved[0]).resolve() != library.resolve():
        raise ValueError('reference loads unexpected library')
    if subprocess.check_output([sys.executable, str(water.GENERATOR)], text=True) != water.GRO.read_text():
        raise ValueError('fixture differs from generator')
    files = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(), Path(force_pressure.__file__).resolve(), Path(water.__file__).resolve(), PROTOCOL, GATE/'LEGACY_START_SCALE_VELOCITY_ADDENDUM.md', PATCH, water.GENERATOR, water.GRO, force_pressure.TOP, bonded.ENVIRONMENT, ROOT/'examples/phase2_legacy_start_scale.rs', ROOT/'Cargo.toml', ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files.append(ROOT/crate/'Cargo.toml')
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins = {str(f.relative_to(ROOT)): bonded.sha(f) for f in files}
    clone = args.candidate_source.resolve(strict=True)
    for path in files:
        rel = path.relative_to(ROOT)
        if rel.parts[0] in ('gumol-core', 'gumol-sim', 'gumol-input') and str(rel) != 'gumol-sim/src/md/integrators.rs':
            if bonded.sha(clone/rel) != bonded.sha(path):
                raise ValueError('candidate source differs beyond patch: ' + str(rel))
    for rel in ('Cargo.toml', 'Cargo.lock', 'examples/phase2_legacy_start_scale.rs'):
        if bonded.sha(clone/rel) != bonded.sha(ROOT/rel):
            raise ValueError('candidate source differs: ' + rel)
    original = (ROOT/'gumol-sim/src/md/integrators.rs').read_text()
    head, tail = original.split('impl Integrator for AnisoBerendsenBarostat {', 1)
    before = '        let previous_cell = system.cell;\n        let applied_scale = self.eta;\n'
    after = ('        let previous_cell = system.cell;\n'
             '        // Experimental timing candidate: evaluate the existing uncorrected\n'
             '        // stress at the saved state and apply its scale in this same step.\n'
             '        let factor = self.compressibility / (3.0 * self.tau);\n'
             '        self.eta = berendsen_scaling(self.stress, system.stress(), factor, self.coupling);\n'
             '        let applied_scale = self.eta;\n')
    if tail.count(before) != 1:
        raise ValueError('candidate anchor differs')
    expected_candidate = head + 'impl Integrator for AnisoBerendsenBarostat {' + tail.replace(before, after, 1)
    expected_patch = ''.join(difflib.unified_diff(original.splitlines(True), expected_candidate.splitlines(True),
                                                   fromfile='a/gumol-sim/src/md/integrators.rs', tofile='b/gumol-sim/src/md/integrators.rs'))
    if PATCH.read_text() != expected_patch or (clone/'gumol-sim/src/md/integrators.rs').read_text() != expected_candidate:
        raise ValueError('candidate differs from the declared patch')
    candidate_integrators = bonded.sha(clone/'gumol-sim/src/md/integrators.rs')
    executables = {str(x): bonded.sha(x) for x in (baseline, candidate, gmx, actual, library)}
    if executables[str(baseline)] == executables[str(candidate)]:
        raise ValueError('candidate and baseline binaries are identical')
    report = {'schema_version': 1, 'status': 'incomplete', 'failure': None, 'input_sha256': pins, 'candidate_integrators_sha256': candidate_integrators, 'executables_sha256': executables, 'gromacs_version': version, 'numpy_version': np.__version__, 'environment': {'OMP_NUM_THREADS': '1', 'RAYON_NUM_THREADS': '1'}, 'artifact_directory': str(args.work_dir), 'commands': [], 'cases': [], 'limitations': 'Reused synthetic fixture; uncorrected stress is not equivalent to reference pressure; no production validation.'}
    try:
        base = args.work_dir
        base.mkdir(parents=True, exist_ok=False)
        def run(command, data=None):
            command = [str(x) for x in command]
            report['commands'].append(command)
            result = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors='replace')
            (base / f"command-{len(report['commands']):03}.log").write_text(result.stdout + '\n' + result.stderr)
            if result.returncode:
                raise RuntimeError(f'command failed: {command}: {result.stderr[-3000:]}')
            return result
        for dt in (1., 2.):
            name = f'{int(dt)}fs'
            (base/(name+'.mdp')).write_text(mdp(dt))
            gumol = {label: json.loads(run([binary, water.GRO, str(dt)]).stdout) for label, binary in [('baseline', baseline), ('candidate', candidate)]}
            pre = run([gmx, 'grompp', '-f', name+'.mdp', '-c', water.GRO, '-p', force_pressure.TOP, '-o', name+'.tpr', '-po', name+'-processed.mdp', '-maxwarn', '2'])
            if len(re.findall(r'WARNING \d+ \[', pre.stderr)) != 1 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 9\.00', pre.stderr):
                raise ValueError('unexpected warnings or degrees of freedom')
            processed = (base/(name+'-processed.mdp')).read_text()
            settings = [('integrator','md-vv'),('dt',str(dt/1000.)),('nsteps','10'),('comm-mode','none'),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),('ref-p','100 100'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','1'),('nstvout','1'),('nstfout','1'),('nstenergy','1'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes'),('tcoupl','no')]
            for key, value in settings:
                if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$', processed)) != 1:
                    raise ValueError('processed reference setting differs: '+key)
            run([gmx, 'mdrun', '-s', name+'.tpr', '-deffnm', name, '-nt', '1', '-nb', 'cpu'])
            log = (base/(name+'.log')).read_text()
            if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*settle\s+\d', log) or re.search(r'(?i)settle (?:warning|failure)', log):
                raise ValueError('reference constraint path differs')
            run([gmx, 'traj', '-s', name+'.tpr', '-f', name+'.trr', '-ox', name+'-position.xvg', '-ov', name+'-velocity.xvg', '-of', name+'-force.xvg', '-ob', name+'-box.xvg', '-xvg', 'none', '-fp'], '0\n')
            ref = {kind: phase.rows(base/(name+'-'+kind+'.xvg'), 11, cols) for kind, cols in [('position', 13), ('velocity', 13), ('force', 13), ('box', 7)]}
            names = [f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
            run([gmx, 'energy', '-f', name+'.edr', '-o', name+'-pressure.xvg', '-xvg', 'xmgrace', '-dp'], '\n'.join(names)+'\n0\n')
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', (base/(name+'-pressure.xvg')).read_text(), re.M)
            if legends != [(str(i), n) for i, n in enumerate(names)] or '@    yaxis  label "(bar)"' not in (base/(name+'-pressure.xvg')).read_text():
                raise ValueError('unexpected pressure labels or units')
            ref['pressure'] = phase.rows(base/(name+'-pressure.xvg'), 11, 10)
            control_scale = np.diag(np.asarray(gumol['baseline']['frames'][1]['applied_scale'], dtype=float))
            candidate_scale = np.diag(np.asarray(gumol['candidate']['frames'][1]['applied_scale'], dtype=float))
            if not np.isfinite(control_scale).all() or not np.isfinite(candidate_scale).all() or np.max(np.abs(candidate_scale - control_scale)) <= 1e-6:
                raise ValueError('candidate does not change the first applied scale')
            report['cases'].append({'dt_fs': dt, 'gromacs': ref, 'gumol': gumol, 'comparison': {label: compare(g, ref, dt) for label, g in gumol.items()}})
        if any(bonded.sha(ROOT / path) != digest for path, digest in pins.items()) or any(bonded.sha(Path(path)) != digest for path, digest in executables.items()) or bonded.sha(clone/'gumol-sim/src/md/integrators.rs') != candidate_integrators:
            raise ValueError('input or executable changed during comparison')
        report['artifact_sha256'] = {f.name: bonded.sha(f) for f in sorted(base.iterdir()) if f.is_file()}
        report['status'] = 'passed' if all(c['comparison']['candidate']['status'] == 'passed' for c in report['cases']) else 'failed'
    except Exception as error:
        report['failure'] = {'type': type(error).__name__, 'message': str(error), 'traceback': traceback.format_exc()}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(report['status'], report['failure'])
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
