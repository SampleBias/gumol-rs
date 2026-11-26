#!/usr/bin/env python3
"""Isolate dispersion pressure conventions on retained membrane states."""
import argparse
import collections
import json
import math
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import phase2
from phase2_membrane_reference import source_system

ROOT = phase2.ROOT
BASE = ROOT / 'dev_archive/generated/phase2-build'
RECOVERY = ROOT / 'dev_archive/generated/phase2-recovery-20261110'
CONVERSION = 16.60538783  # (kJ/mol)/nm^3 to bar


def mixture_force_tail(types, volume, cutoff=1.0):
    """Isotropic tail virial pressure for Lorentz-Berthelot LJ parameters."""
    total = 0.0
    for (si, ei), ni in types.items():
        for (sj, ej), nj in types.items():
            sigma = (si + sj) / 2.0
            epsilon = math.sqrt(ei * ej)
            a, b = 4 * epsilon * sigma**12, 4 * epsilon * sigma**6
            total += ni * nj * (4 * a / (3 * cutoff**9) - 2 * b / cutoff**3)
    return (2 * math.pi / (3 * volume**2)) * total * CONVERSION


def reference_lj_energies(kind, capture):
    """Independently toggle OpenMM's energy correction on the same LJ state."""
    return lj_energies(source_system(kind), capture)


def lj_energies(system, capture):
    import openmm as mm
    from openmm import unit
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    types = collections.Counter()
    for i in range(nb.getNumParticles()):
        charge, sigma, epsilon = nb.getParticleParameters(i)
        types[(sigma.value_in_unit(unit.nanometer),
               epsilon.value_in_unit(unit.kilojoule_per_mole))] += 1
        nb.setParticleParameters(i, 0 * charge, sigma, epsilon)
    for i in range(nb.getNumExceptions()):
        a, b, charge, sigma, epsilon = nb.getExceptionParameters(i)
        nb.setExceptionParameters(i, a, b, 0 * charge, sigma, epsilon)
    nb.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
    nb.setCutoffDistance(1 * unit.nanometer)
    nb.setUseSwitchingFunction(False)
    nb.setForceGroup(1)
    box = np.asarray(capture['box_nm'], dtype=float)
    positions = np.asarray(capture['positions_nm'], dtype=float)
    if positions.shape != (system.getNumParticles(), 3) or not np.isfinite(positions).all():
        raise ValueError('invalid reference positions')
    system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i])) * unit.nanometer for i in range(3)))
    energies = {}
    for enabled in (False, True):
        nb.setUseDispersionCorrection(enabled)
        integrator = mm.VerletIntegrator(.001 * unit.picosecond)
        ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
        ctx.setPositions(positions * unit.nanometer)
        energy = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not math.isfinite(energy):
            raise ValueError('nonfinite independent energy')
        energies[str(enabled).lower()] = energy
        del ctx, integrator
    return energies, types


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--prior', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, prior, output = (p.resolve() for p in (args.binary, args.prior, args.output))
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'cases': [],
              'scope': 'Diagnostic convention audit; does not change original comparison, establish NPT validity or accept Phase 2.'}
    try:
        previous = phase2.load_json((prior / 'manifest.json').read_text())
        if previous['status'] != 'unresolved_pressure_or_numerical_screens':
            raise ValueError('unexpected original pressure outcome')
        from openmm import app
        inputs = [Path(__file__).resolve(), ROOT / 'examples/phase2_membrane_pressure.rs',
                  ROOT / 'scripts/phase2_membrane_reference.py', binary, prior / 'manifest.json',
                  BASE / 'full-popc-source/popc-pairs-normalized.prmtop',
                  BASE / 'full-popc-continuous-9/stage-2.inpcrd',
                  BASE / 'walp-assembly-1/walp23-popc.prmtop', BASE / 'walp-assembly-1/mapping.json',
                  BASE / 'walp-refine-5/stage-2.inpcrd',
                  ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                  Path(app.__file__).resolve().parent / 'data/amber14/protein.ff14SB.xml']
        for kind in ('popc', 'walp'):
            inputs.append(prior / f'{kind}-minimized' / 'capture.json')
        report['input_sha256'] = phase2.snapshot_sources(inputs, output)
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for kind in ('popc', 'walp'):
            top = BASE / ('full-popc-source/popc-pairs-normalized.prmtop' if kind == 'popc'
                          else 'walp-assembly-1/walp23-popc.prmtop')
            coords = BASE / ('full-popc-continuous-9/stage-2.inpcrd' if kind == 'popc'
                             else 'walp-refine-5/stage-2.inpcrd')
            old_capture = phase2.load_json((prior / f'{kind}-minimized' / 'capture.json').read_text())
            captures = {}
            for enabled in (True, False):
                command = [str(binary), str(top), str(coords)]
                if not enabled:
                    command.append('--no-dispersion')
                start = time.monotonic()
                child = subprocess.run(command, env=env, capture_output=True, text=True, timeout=300, check=False)
                if child.returncode:
                    raise ValueError(f'{kind} dispersion={enabled}: exit {child.returncode}: {child.stderr[-1000:]}')
                capture = phase2.load_json(child.stdout)
                phase2.write_json(output / f'{kind}-dispersion-{str(enabled).lower()}.json', capture)
                captures[enabled] = capture
                print(f'{kind} dispersion={enabled}: {time.monotonic()-start:.1f} s', flush=True)
            on, off = captures[True], captures[False]
            differences = {}
            for label, candidate in (('without_dispersion', off), ('original_capture', old_capture)):
                differences[label] = {
                    field: float(np.max(np.abs(np.asarray(on[field]) - np.asarray(candidate[field]))))
                    for field in ('positions_nm', 'velocities_nm_ps', 'box_nm', 'forces_kj_mol_nm')
                }
            limits = {'positions_nm': 1e-8, 'velocities_nm_ps': 1e-8,
                      'box_nm': 1e-10, 'forces_kj_mol_nm': 1e-4}
            if (on['dispersion_correction'] is not True or off['dispersion_correction'] is not False
                    or any(not math.isfinite(value) or value > limits[field]
                           for row in differences.values() for field, value in row.items())):
                raise ValueError('native toggle changed the diagnostic state')
            energies, types = reference_lj_energies(kind, on)
            volume = math.prod(on['box_nm'])
            reference_pressure = (energies['true'] - energies['false']) / volume * CONVERSION
            native_delta = [a-b for a,b in zip(on['pressure_bar'],off['pressure_bar'])]
            analytic_virial = mixture_force_tail(types, volume)
            previous_case = next(c for c in previous['cases'] if c['kind'] == kind and c['state'] == 'minimized')
            original_diff = [a['native_bar'] - a['reference_bar'] for a in previous_case['axes']]
            predicted = [v-reference_pressure for v in native_delta]
            residual = [a-b for a,b in zip(original_diff,predicted)]
            result = {'kind':kind, 'reference_lj_energy_kj_mol':energies,
                      'state_maximum_absolute_differences':differences, 'state_comparison_limits':limits,
                      'reference_energy_tail_pressure_bar':reference_pressure,
                      'native_force_tail_pressure_bar':native_delta,
                      'analytic_force_tail_pressure_bar':analytic_virial,
                      'prior_native_minus_reference_bar':original_diff,
                      'predicted_convention_difference_bar':predicted,
                      'unexplained_residual_bar':residual,
                      'diagnostic_tolerance_bar':0.1}
            result['diagnostic_passed'] = (max(abs(x) for x in residual) < 0.1
                                           and max(abs(x-analytic_virial) for x in native_delta) < 0.1)
            report['cases'].append(result)
            print(json.dumps(result), flush=True)
        if any(phase2.sha(path) != digest for path, digest in report['input_sha256'].items()):
            raise ValueError('audit input changed while running')
        report['status'] = ('dispersion_convention_explains_bounded_offsets'
                            if all(c['diagnostic_passed'] for c in report['cases'])
                            else 'dispersion_convention_does_not_explain_all_offsets')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(json.dumps({'status':report['status'], 'failure':report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
