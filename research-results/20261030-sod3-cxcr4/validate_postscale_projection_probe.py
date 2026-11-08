#!/usr/bin/env python3
"""Compare post-scaling projection on matched constrained GROMACS states."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import generate_phase02_factorial_multicell as generator
import prepare_postscale_projection_probe as prepare
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_factorial_multicell as prior_compare
import validate_phase02_legacy_start_scale as prior
import validate_phase02_sync_multi_crossing as multi

ROOT, GATE = prepare.ROOT, prepare.GATE
FIXTURES = {name: GATE/f'factorial-multicell-{name}.gro' for name in generator.BOXES}
LIMITS = {'positions_nm': 1e-6, 'velocities_nm_ps': 1e-4, 'forces_kj_mol_nm': 1e-5,
          'box_nm': 1e-6, 'pressure_bar': 0.005}


def bond_error(position, box):
    p, box = np.asarray(position), np.asarray(box)
    errors = []
    for a, b in ((0, 1), (2, 3)):
        delta = p[a]-p[b]
        delta -= box*np.rint(delta/box)
        errors.append(abs(float(np.linalg.norm(delta))/0.1-1.0))
    return max(errors)


def compare(data, reference, dt, mode):
    if (data.get('schema_version') != 1 or data.get('dt_fs') != dt or data.get('mode') != mode or
            len(data.get('frames', [])) != 41):
        raise ValueError('invalid Gumol probe identity')
    fields = [('positions_nm', 'position', (4, 3)), ('velocities_nm_ps', 'velocity', (4, 3)),
              ('forces_kj_mol_nm', 'force', (4, 3)), ('box_nm', 'box', (3,)),
              ('pressure_bar', 'pressure', (3, 3))]
    worst, counts, first, geometry = {}, {}, {}, []
    for step, frame in enumerate(data['frames']):
        if frame['step'] != step or abs(frame['time_ps'] - step*dt/1000) > 1e-10:
            raise ValueError('invalid Gumol frame time')
        for key, reference_key, shape in fields:
            value = np.asarray(frame[key], dtype=float)
            expected = reference[reference_key][step, 1:1+value.size].reshape(shape)
            if value.shape != shape or not np.isfinite(value).all():
                raise ValueError(f'invalid frame {key}')
            delta = value-expected
            if key == 'positions_nm':
                box = reference['box'][step, 1:4]
                delta -= box*np.rint(delta/box)
            error = np.abs(delta)
            worst[key] = max(worst.get(key, 0.0), float(np.max(error)))
            count = int(np.count_nonzero(error > LIMITS[key]))
            counts[key] = counts.get(key, 0) + count
            if count and key not in first:
                first[key] = {'step': step, 'maximum_error': float(np.max(error)), 'limit': LIMITS[key]}
        geometry.append(bond_error(frame['positions_nm'], frame['box_nm']))
        scale = np.asarray(frame['applied_scale'], dtype=float)
        if scale.shape != (3, 3) or not np.isfinite(scale).all() or np.min(np.diag(scale)) <= 0:
            raise ValueError('invalid pressure scale')
        if step < 40:
            next_box = np.asarray(data['frames'][step+1]['box_nm'])
            if np.max(np.abs(np.diag(scale)-next_box/np.asarray(frame['box_nm']))) > 1e-12:
                raise ValueError('scale does not match next box')
    geometry_limit = max(geometry) <= 1e-9
    return {'status': 'passed' if not any(counts.values()) and (mode != 'projected' or geometry_limit) else 'failed',
            'max_error': worst, 'failed_component_counts': counts, 'first_failure': first,
            'max_relative_bond_error': max(geometry), 'bond_error_at_steps_0_1_40': [geometry[i] for i in (0, 1, 40)],
            'projected_geometry_limit_passed': geometry_limit}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('gumol', 'gmx', 'source', 'work-dir', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new output paths')
    env = dict(os.environ, OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
    gumol, gmx, clone = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True), args.source.resolve(strict=True)
    version = subprocess.check_output([str(gmx), '--version'], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    library = actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    expected = json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256']
    if bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or 'Precision:           double' not in version:
        raise ValueError('GROMACS identity differs from pinned double-precision build')
    deps = subprocess.check_output(['ldd', str(actual)], env=env, text=True)
    resolved = [line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved) != 1 or Path(resolved[0]).resolve() != library.resolve():
        raise ValueError('GROMACS linked library differs')
    if (clone/prepare.REL).read_text() != prepare.candidate((ROOT/prepare.REL).read_text()):
        raise ValueError('candidate source differs')
    if (clone/'examples/phase2_postscale_projection.rs').read_text() != prepare.example(prepare.TEMPLATE.read_text()):
        raise ValueError('candidate example differs')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in (ROOT/crate/'src').rglob('*.rs'):
            rel = path.relative_to(ROOT)
            if rel != prepare.REL and bonded.sha(path) != bonded.sha(clone/rel):
                raise ValueError(f'unexpected source difference: {rel}')
    for name, path in FIXTURES.items():
        if path.read_text() != generator.generate(name):
            raise ValueError('fixture differs from generator')
    files = [Path(__file__).resolve(), Path(prepare.__file__).resolve(), Path(generator.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(prior_compare.__file__).resolve(), Path(phase.__file__).resolve(),
             Path(multi.__file__).resolve(), Path(bonded.__file__).resolve(), multi.TOP, bonded.ENVIRONMENT,
             GATE/'ELONGATED_EWALD_PROJECTION_PROTOCOL.md', GATE/'postscale-projection-experimental.patch',
             GATE/'postscale-projection-example.rs.txt', ROOT/prepare.REL, clone/prepare.REL,
             *FIXTURES.values(), gumol, gmx, actual, library]
    pins = {str(path): bonded.sha(path) for path in files}
    args.work_dir.mkdir(parents=True)
    report = {'schema_version': 1, 'kind': 'postscale-projection-matched-reference', 'status': 'incomplete',
              'failure': None, 'input_sha256': pins, 'gromacs_version': version, 'numpy_version': np.__version__,
              'limits': LIMITS, 'cases': [], 'commands': [],
              'limitations': 'Experimental velocity correction and post-scale impulse are omitted; no thermostat, POPC, ensemble or application validation.'}
    try:
        def run(command, text=None):
            command = [str(x) for x in command]
            report['commands'].append(command)
            result = subprocess.run(command, cwd=args.work_dir, env=env, input=text, text=True,
                                    capture_output=True, timeout=120, errors='replace')
            (args.work_dir/f"command-{len(report['commands']):03}.log").write_text(result.stdout+'\n'+result.stderr)
            if result.returncode:
                raise RuntimeError(f'{command}: {result.stderr[-1500:]}')
            return result
        for name in generator.BOXES:
            for dt in (1.0, 2.0):
                tag = f'{name}-{int(dt)}fs'
                case = {'box': name, 'dt_fs': dt, 'arms': {}}
                report['cases'].append(case)
                arms = {mode: json.loads(run([gumol, FIXTURES[name], str(dt), mode]).stdout)
                        for mode in ('baseline', 'projected')}
                mdp = prior.mdp(dt).replace('nsteps = 10', 'nsteps = 40').replace('ref-p = 100 100', 'ref-p = 110 90')
                (args.work_dir/(tag+'.mdp')).write_text(mdp)
                pre = run([gmx, 'grompp', '-f', tag+'.mdp', '-c', FIXTURES[name], '-p', multi.TOP,
                           '-o', tag+'.tpr', '-po', tag+'-processed.mdp', '-maxwarn', '2'])
                if (len(re.findall(r'WARNING \d+ \[', pre.stderr)) != 2 or
                    'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or
                    'You are not using center of mass motion removal' not in pre.stderr or
                    not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00', pre.stderr)):
                    raise ValueError('unexpected reference warnings or degrees of freedom')
                processed = (args.work_dir/(tag+'-processed.mdp')).read_text()
                settings = [('integrator','md-vv'),('dt',str(dt/1000)),('nsteps','40'),('comm-mode','none'),
                    ('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),
                    ('ref-p','110 90'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),
                    ('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),
                    ('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','1'),
                    ('nstvout','1'),('nstfout','1'),('nstenergy','1'),('nstcalcenergy','1'),('gen-vel','no'),
                    ('continuation','yes'),('tcoupl','no')]
                for key, value in settings:
                    if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$', processed)) != 1:
                        raise ValueError(f'reference setting differs: {key}')
                run([gmx, 'mdrun', '-s', tag+'.tpr', '-deffnm', tag, '-nt', '1', '-nb', 'cpu'])
                log = (args.work_dir/(tag+'.log')).read_text()
                if ('Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d', log)
                        or re.search(r'(?i)lincs (?:warning|failure)', log)):
                    raise ValueError('reference constraint path differs')
                run([gmx, 'traj', '-s', tag+'.tpr', '-f', tag+'.trr', '-ox', tag+'-position.xvg',
                     '-ov', tag+'-velocity.xvg', '-of', tag+'-force.xvg', '-ob', tag+'-box.xvg', '-xvg', 'none', '-fp'], '0\n')
                ref = {kind: phase.rows(args.work_dir/(tag+'-'+kind+'.xvg'), 41, cols)
                       for kind, cols in [('position',13),('velocity',13),('force',13),('box',7)]}
                names = [f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
                run([gmx, 'energy', '-f', tag+'.edr', '-o', tag+'-pressure.xvg', '-xvg', 'xmgrace', '-dp'], '\n'.join(names)+'\n0\n')
                text = (args.work_dir/(tag+'-pressure.xvg')).read_text()
                legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.M)
                if legends != [(str(i), n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                    raise ValueError('pressure columns differ')
                ref['pressure'] = phase.rows(args.work_dir/(tag+'-pressure.xvg'), 41, 10)
                ref = prior_compare.validate_reference(ref, dt, name)
                reference_geometry = [bond_error(ref['position'][i, 1:].reshape(4,3), ref['box'][i,1:4]) for i in range(41)]
                case['reference_max_relative_bond_error'] = max(reference_geometry)
                for mode, data in arms.items():
                    case['arms'][mode] = compare(data, ref, dt, mode)
                pressure_delta = np.asarray([arms['projected']['frames'][i]['pressure_bar'] for i in range(41)]) - np.asarray([arms['baseline']['frames'][i]['pressure_bar'] for i in range(41)])
                case['max_pressure_difference_between_arms_bar'] = float(np.max(np.abs(pressure_delta)))
        if any(bonded.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('inputs changed during run')
        report['artifact_sha256'] = {p.name: bonded.sha(p) for p in args.work_dir.iterdir() if p.is_file()}
        report['status'] = 'passed' if all(c['arms']['baseline']['status'] == 'passed' and c['arms']['projected']['status'] == 'passed' for c in report['cases']) else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    with args.output.open('x') as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': report['cases']}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
