#!/usr/bin/env python3
"""Check cutoff-corrected fixed-cell TIP3P energy and XML reference forces."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit

import validate_popc_source_gromacs as base
import validate_tip3p_trajectory as ref
import tip3p_nve_energy as shift_helper

ROOT, GATE = ref.ROOT, ref.GATE
CAPTURES = ROOT/'dev_archive/generated/tip3p-nve-capture-20261109'
PROTOCOL = GATE/'TIP3P_NVE_PROTOCOL.md'
FOLLOWUP = GATE/'TIP3P_NVE_SHIFT_CONTROL_FOLLOWUP.md'
OUT = ROOT/'dev_archive/generated/tip3p-nve-shift-followup-20261109'
RCUT, BAR = .7, 16.60538783


def worker(dt):
    data = json.loads((CAPTURES/f'{dt}fs.json').read_text())
    if data['completed_steps'] != 5000 or len(data['frames']) != 501 or data['timestep_fs'] != dt:
        raise ValueError('incomplete NVE capture')
    alpha = float(data['ewald_alpha_per_nm'])
    box = ref.vector(data['box_nm'], (3,))
    if not math.isfinite(alpha) or alpha <= 0 or not np.allclose(box, [1.55]*3, rtol=0, atol=1e-8):
        raise ValueError('invalid Ewald alpha or fixed cell')
    pdb = app.PDBFile(str(ref.FIXTURE/'tip3p.pdb'))
    ff = app.ForceField('amber14/tip3p.xml')
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.Ewald, nonbondedCutoff=RCUT*unit.nanometer,
                             ewaldErrorTolerance=1e-10, rigidWater=False, constraints=None,
                             removeCMMotion=False)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)
    if system.getNumParticles() != 342 or nb.getNumExceptions() != 342:
        raise ValueError('reference water identity differs')
    params = [nb.getParticleParameters(i) for i in range(342)]
    charges = np.array([p[0].value_in_unit(unit.elementary_charge) for p in params])
    sigmas = np.array([p[1].value_in_unit(unit.nanometer) for p in params])
    eps = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in params])
    if not np.isfinite(charges).all() or not np.isfinite(sigmas).all() or not np.isfinite(eps).all() or np.min(eps) < 0:
        raise ValueError('invalid reference nonbonded parameters')
    expected = {(3*w+a, 3*w+b) for w in range(114) for a, b in ((0, 1), (0, 2), (1, 2))}
    exceptions = {tuple(sorted((int(nb.getExceptionParameters(i)[0]), int(nb.getExceptionParameters(i)[1]))))
                  for i in range(nb.getNumExceptions())}
    if exceptions != expected:
        raise ValueError('reference exclusion pairs differ')
    pi, pj = np.triu_indices(342, 1)
    keep = pi//3 != pj//3
    pi, pj = pi[keep], pj[keep]
    s6 = ((sigmas[pi]+sigmas[pj])/(2*RCUT))**6
    cutoff_values = 4*np.sqrt(eps[pi]*eps[pj])*(s6*s6-s6)
    cutoff_values += 138.935456*charges[pi]*charges[pj]*math.erfc(alpha*RCUT)/RCUT
    integ = mm.VerletIntegrator(.001*unit.picoseconds)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName('Reference'))
    ref.set_box(ctx, box)
    raw, shifted, checkpoints, max_force = [], [], [], 0.
    first_ref_energy = first_gumol_energy = None
    total_force_failures = energy_failures = 0
    first_failure = {}
    for index, frame in enumerate(data['frames']):
        step = 10*index
        if frame['step'] != step:
            raise ValueError('NVE frame identity differs')
        q = ref.vector(frame['positions_nm'], (342, 3))
        potential, kinetic, temp = (float(frame[x]) for x in ('potential_kj_mol', 'kinetic_kj_mol', 'temperature_k'))
        if not all(math.isfinite(x) for x in (potential, kinetic, temp)) or temp <= 0:
            raise ValueError('nonfinite energy or temperature')
        shift = shift_helper.cutoff_shift(q, box, pi, pj, cutoff_values, RCUT)
        raw.append(potential+kinetic)
        shifted.append(potential+kinetic+shift)
        if step % 500 == 0:
            whole = ref.whole_waters(q, box)
            ctx.setPositions(whole*unit.nanometer)
            state = ctx.getState(getEnergy=True, getForces=True)
            energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            force = ref.vector(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer), (342, 3))
            actual = ref.vector(frame['forces_kj_mol_nm'], (342, 3))
            error = np.abs(actual-force)
            failures = int(np.sum(error > .01+1e-4*np.abs(force)))
            total_force_failures += failures
            if first_ref_energy is None:
                first_ref_energy, first_gumol_energy = energy, potential
            ref_delta, gumol_delta = energy-first_ref_energy, potential-first_gumol_energy
            delta_error = abs(gumol_delta-ref_delta)
            delta_limit = .01+1e-5*abs(ref_delta)
            if delta_error > delta_limit:
                energy_failures += 1
            if failures and 'force' not in first_failure:
                first_failure['force'] = step
            if delta_error > delta_limit and 'potential_change' not in first_failure:
                first_failure['potential_change'] = step
            max_force = max(max_force, float(np.max(error)))
            checkpoints.append({'step': step, 'reference_energy_change_kj_mol': ref_delta,
                                'potential_change_error_kj_mol': delta_error,
                                'potential_change_limit_kj_mol': delta_limit,
                                'max_force_component_error_kj_mol_nm': float(np.max(error)),
                                'force_components_over_limit': failures, 'cutoff_shift_kj_mol': shift})
    raw, shifted = np.asarray(raw), np.asarray(shifted)
    raw_deviation = float(np.max(np.abs(raw-raw[0])))
    shifted_deviation = float(np.max(np.abs(shifted-shifted[0])))
    if shifted_deviation > .05*114:
        first_failure['shifted_energy'] = int(10*np.flatnonzero(np.abs(shifted-shifted[0]) > .05*114)[0])
    print(json.dumps({'passed': bool(not first_failure), 'steps': 5000, 'samples': len(raw),
                      'maximum_raw_energy_deviation_kj_mol': raw_deviation,
                      'maximum_shifted_energy_deviation_kj_mol': shifted_deviation,
                      'shifted_energy_limit_kj_mol': .05*114, 'initial_energy_kj_mol': float(raw[0]),
                      'final_raw_energy_change_kj_mol': float(raw[-1]-raw[0]),
                      'final_shifted_energy_change_kj_mol': float(shifted[-1]-shifted[0]),
                      'force_components_over_limit': total_force_failures, 'potential_change_failures': energy_failures,
                      'maximum_force_component_error_kj_mol_nm': max_force,
                      'first_failed_step': first_failure, 'checkpoints': checkpoints}, allow_nan=False))


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-nve-shift-followup-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.stdout', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite NVE reference')
    capture_path = GATE/f'tip3p-nve-capture-{dt}fs.json'
    capture = json.loads(capture_path.read_text())
    trajectory = CAPTURES/f'{dt}fs.json'
    if capture['status'] != 'passed' or base.sha(trajectory) != capture['run']['stdout_sha256']:
        raise ValueError('capture failed or changed')
    original = GATE/f'tip3p-nve-reference-{dt}fs.json'
    if json.loads(original.read_text())['status'] != 'passed':
        raise ValueError('original NVE reference did not pass')
    paths = [Path(__file__).resolve(), Path(ref.__file__).resolve(), Path(shift_helper.__file__).resolve(),
             PROTOCOL, FOLLOWUP, original, capture_path, trajectory,
             ref.FIXTURE_REPORT, ref.FIXTURE/'tip3p.pdb', ref.XML]
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'timestep_fs': dt}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', str(dt)]
        start = time.monotonic()
        with stdout_path.open('xb') as stdout, stderr_path.open('xb') as stderr:
            process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=stdout, stderr=stderr,
                                       stdin=subprocess.DEVNULL, preexec_fn=limit)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 180:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
                         'stdout_sha256': base.sha(stdout_path), 'stderr_sha256': base.sha(stderr_path)}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'NVE reference failed: {stderr_path.read_text(errors="replace")[-2000:]}')
        report['result'] = json.loads(stdout_path.read_text())
        previous = json.loads(original.read_text())['result']
        difference = abs(report['result']['maximum_shifted_energy_deviation_kj_mol']-
                         previous['maximum_shifted_energy_deviation_kj_mol'])
        report['repeat_maximum_shifted_energy_difference_kj_mol'] = difference
        if difference > 1e-9:
            raise ValueError('shift helper changed the previous energy result')
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during NVE check')
        if report['result']['passed']:
            report['status'] = 'passed'
        else:
            report['failure'] = 'energy drift, force or energy-change criterion failed'
    except Exception as error:
        report['failure'] = str(error)
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'timestep_fs', 'run', 'result')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--worker', type=int, choices=(1, 2))
    parser.add_argument('--case', type=int, choices=(1, 2))
    args = parser.parse_args()
    if args.worker is not None:
        worker(args.worker)
    elif args.case is not None:
        main(args.case)
    else:
        parser.error('select --case or --worker')
