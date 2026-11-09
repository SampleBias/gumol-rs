#!/usr/bin/env python3
"""Compare the complete original POPC topology with Gumol's Amber import."""
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
OUT = ROOT/'dev_archive/generated/popc-source-gromacs-residue-followup-20261108'
REPORT = GATE/'popc-source-gromacs-residue-followup.json'
PROTOCOL = GATE/'POPC_GROMACS_RESIDUE_TYPES_FOLLOWUP_PROTOCOL.md'
TOP = ROOT/'research-results/20261030-sod3-cxcr4/source/zenodo-popc.top'
GRO = ROOT/'research-results/20261030-sod3-cxcr4/source/zenodo-popc.gro'
AMBER = ROOT/'dev_archive/generated/popc-patch-smoke-20261108/source-full.prmtop'
CRD = ROOT/'dev_archive/generated/popc-patch-smoke-20261108/source-full.inpcrd'
GMXDIR = ROOT/'dev_archive/generated/elongated-ewald-projection-20261108/binaries'
GMX = GMXDIR/'gmx_d'
BINARY = ROOT/'target/release/examples/phase2_pme_configured_virial'

MDP = '''integrator = md
dt = 0.001
nsteps = 0
nstxout = 1
nstvout = 0
nstfout = 1
nstenergy = 1
constraints = none
continuation = yes
comm-mode = none
cutoff-scheme = Verlet
nstlist = 1
rlist = 1.0
coulombtype = PME
rcoulomb = 1.0
coulomb-modifier = none
vdw-type = cut-off
vdw-modifier = none
rvdw = 1.0
DispCorr = no
pbc = xyz
pme-order = 6
fourierspacing = {spacing}
ewald-rtol = 1e-9
tcoupl = no
pcoupl = no
gen-vel = no
define = -DFLEXIBLE
'''


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def limit():
    n = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (n, n))


def run(command, directory, label, answer=None):
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               LD_LIBRARY_PATH='/tmp/gumol-phase2-gmx-reference')
    start = time.monotonic()
    with (directory/f'{label}.stdout').open('xb') as stdout, (directory/f'{label}.stderr').open('xb') as stderr:
        child = subprocess.Popen([str(v) for v in command], cwd=directory, env=env, stdout=stdout,
                                 stderr=stderr, stdin=subprocess.PIPE if answer is not None else subprocess.DEVNULL,
                                 preexec_fn=limit)
        if answer is not None:
            child.stdin.write(answer.encode())
            child.stdin.close()
        timed_out = False
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic()-start >= 180:
                child.kill()
                _, status, usage = os.wait4(child.pid, 0)
                timed_out = True
                break
            time.sleep(.05)
    return {'command': [str(v) for v in command], 'directory': str(directory),
            'exit_code': os.waitstatus_to_exitcode(status), 'timed_out': timed_out,
            'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
            'stdout_sha256': sha(directory/f'{label}.stdout'),
            'stderr_sha256': sha(directory/f'{label}.stderr')}


def compare(actual, expected, absolute, relative):
    if actual.shape != (32512, 3) or expected.shape != (32512, 3):
        raise ValueError('force arrays have incorrect shape')
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('force array has nonfinite values')
    delta = np.abs(actual-expected)
    idx = np.unravel_index(np.argmax(delta), delta.shape)
    return {'max_absolute_kj_mol_nm': float(delta[idx]), 'max_atom': int(idx[0]), 'max_axis': int(idx[1]),
            'rms_kj_mol_nm': float(np.sqrt(np.mean(delta**2))),
            'components_over_limit': int(np.sum(delta > absolute+relative*np.abs(expected)))}


def gromacs_values(directory):
    energy = np.loadtxt(directory/'energy.xvg')
    values = np.loadtxt(directory/'forces.xvg')
    if energy.shape != (2,) or values.shape != (1+3*32512,):
        raise ValueError(f'GROMACS output shape differs: {energy.shape}, {values.shape}')
    if not np.isfinite(energy).all() or not np.isfinite(values).all():
        raise ValueError('nonfinite GROMACS output')
    return float(energy[1]), values[1:].reshape((32512, 3))


def gumol_values(path):
    lines = path.read_text().splitlines()
    if len(lines) != 32516 or lines[0].split()[0] != 'energy':
        raise ValueError('invalid Gumol energy or force count')
    rows = [line.split() for line in lines[1:32513]]
    if any(len(row) != 4 or row[0] != 'force' for row in rows):
        raise ValueError('invalid Gumol force labels')
    energy = float(lines[0].split()[1])
    if not np.isfinite(energy):
        raise ValueError('nonfinite Gumol energy')
    return energy, np.asarray([[float(v) for v in row[1:]] for row in rows])


def wrong_topology():
    lines = TOP.read_text().splitlines(keepends=True)
    section, removed, out = '', 0, []
    for line in lines:
        stripped = line.strip()
        if stripped.startswith('[') and ']' in stripped:
            section = stripped[1:stripped.index(']')].strip().lower()
        if section == 'pairs_nb' and stripped and not stripped.startswith((';', '#', '[')):
            removed += 1
            continue
        out.append(line)
    if removed != 45568:
        raise ValueError(f'unexpected pairs_nb count: {removed}')
    path = OUT/'missing-pairs.top'
    path.write_text(''.join(out))
    return path, removed


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite an earlier attempt')
    if sha(TOP) != 'fe563e68ad5a6759b1279c483ec4be77580bfdca570bac07d2322fa6d2a56959' or sha(GRO) != '5ec34d5a49f208af18b20eaeb97276bd5737e3c8bf6ef265f20fde3718b3e702':
        raise ValueError('source topology or coordinates differ from pinned dataset')
    OUT.mkdir(parents=True)
    inputs = [Path(__file__).resolve(), PROTOCOL, GATE/'POPC_SOURCE_GROMACS_REFERENCE_PROTOCOL.md',
              GATE/'popc-source-gromacs-reference.json', GATE/'popc-gromacs-before-residue-types.py.txt',
              TOP, GRO, AMBER, CRD, GMX,
              GMXDIR/'libgromacs_d.so.9.0.0', BINARY, ROOT/'Cargo.lock',
              ROOT/'examples/phase2_pme_configured_virial.rs', ROOT/'gumol-input/src/amber.rs',
              ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'gumol-core/src/energy/functions.rs']
    pins = {str(p): sha(p) for p in inputs}
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'runs': [], 'failure': None, 'openmm_version': mm.version.version}
    try:
        g = app.GromacsGroFile(str(GRO))
        a = app.AmberInpcrdFile(str(CRD))
        gp = np.asarray(g.positions.value_in_unit(unit.nanometer))
        ap = np.asarray(a.positions.value_in_unit(unit.nanometer))
        gb = np.asarray(g.getPeriodicBoxVectors().value_in_unit(unit.nanometer))
        ab = np.asarray(a.boxVectors.value_in_unit(unit.nanometer))
        if gp.shape != (32512, 3) or gp.shape != ap.shape or gb.shape != (3, 3) or ab.shape != gb.shape:
            raise ValueError('source/Amber coordinates or cell shape differ')
        report['coordinate_max_difference_nm'] = float(np.max(np.abs(gp-ap)))
        report['cell_max_difference_nm'] = float(np.max(np.abs(gb-ab)))
        if report['coordinate_max_difference_nm'] > 1e-7 or report['cell_max_difference_nm'] > 1e-7:
            raise ValueError('source/Amber positions or cells differ')
        wrong, report['removed_pairs_nb'] = wrong_topology()

        def execute(command, directory, label, answer=None):
            result = run(command, directory, label, answer)
            report['runs'].append(result)
            print(json.dumps({'case': directory.name, 'step': label, 'exit': result['exit_code'],
                              'seconds': result['wall_seconds']}), flush=True)
            if result['exit_code'] != 0 or result['timed_out']:
                raise RuntimeError(f'{directory.name}/{label} failed: {(directory/f"{label}.stderr").read_text(errors="replace")[-2500:]}')

        values = {}
        for name, spacing, topology in (('coarse', '0.05', TOP), ('fine', '0.04', TOP), ('missing_pairs', '0.04', wrong)):
            directory = OUT/name
            directory.mkdir()
            (directory/'settings.mdp').write_text(MDP.format(spacing=spacing))
            (directory/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
            execute([GMX, 'grompp', '-f', 'settings.mdp', '-c', GRO, '-p', topology,
                     '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'], directory, 'grompp')
            execute([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-noconfout'], directory, 'mdrun')
            execute([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg', '-xvg', 'none', '-fp'], directory, 'traj', '0\n')
            execute([GMX, 'energy', '-f', 'run.edr', '-o', 'energy.xvg', '-xvg', 'none', '-dp'], directory, 'energy', 'Potential\n0\n')
            values[name] = gromacs_values(directory)
        execute([BINARY, AMBER, CRD, '1e-9'], OUT, 'gumol')
        gumol_energy, gumol_force = gumol_values(OUT/'gumol.stdout')
        coarse_energy, coarse_force = values['coarse']
        fine_energy, fine_force = values['fine']
        report['energies_kj_mol'] = {'gumol': gumol_energy, 'reference_coarse': coarse_energy, 'reference_fine': fine_energy}
        report['energy_error'] = abs(gumol_energy-fine_energy)
        report['energy_limit'] = .01+1e-5*abs(fine_energy)
        report['reference_energy_difference'] = abs(coarse_energy-fine_energy)
        report['reference_energy_limit'] = .001+1e-6*abs(fine_energy)
        report['force'] = compare(gumol_force, fine_force, .01, 1e-4)
        report['reference_force'] = compare(coarse_force, fine_force, .001, 1e-5)
        report['missing_pairs_control'] = compare(values['missing_pairs'][1], fine_force, .01, 1e-4)
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_difference'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0 and
                  report['missing_pairs_control']['components_over_limit'] > 0)
        if any(sha(path) != pins[str(path)] for path in inputs):
            raise ValueError('inputs changed during calculation')
        report['status'] = 'passed' if passed else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): sha(p) for p in OUT.rglob('*') if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'energies_kj_mol', 'energy_error',
          'energy_limit', 'force', 'reference_force', 'missing_pairs_control')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
