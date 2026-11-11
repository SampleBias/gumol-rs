#!/usr/bin/env python3
"""Compare native and independent forces on projected published POPC frames."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import phase2

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-force-comparison-protocol-v1.json'
RECONSTRUCTION_PROTOCOL = GATE/'published-popc-frame-reconstruction-protocol-v1.json'
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111/reconstructed-v1'
TOPOLOGY = ROOT/'dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop'


def reference_worker(coordinates, output, grid, alpha):
    import openmm as mm
    from openmm import app, unit
    from phase2_membrane_reference import source_system
    inp = app.AmberInpcrdFile(str(coordinates))
    system = source_system('popc')
    nb = next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.PME)
    nb.setCutoffDistance(1*unit.nanometer)
    nb.setPMEParameters(alpha/unit.nanometer,*grid)
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    system.setDefaultPeriodicBoxVectors(*inp.boxVectors)
    integrator = mm.VerletIntegrator(.001*unit.picosecond)
    context = mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
    context.setPositions(inp.positions)
    state = context.getState(getEnergy=True,getForces=True)
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    if forces.shape != (32512,3) or not np.isfinite(forces).all() or not np.isfinite(energy):
        raise ValueError('invalid independent reference output')
    np.save(output/'forces.npy',forces)
    print(json.dumps({'atoms':system.getNumParticles(),'energy_kj_mol':energy,'grid':grid,
                      'openmm_version':mm.__version__},allow_nan=False))


def run(command, directory, timeout, memory):
    directory.mkdir()
    env = dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    def bound():
        resource.setrlimit(resource.RLIMIT_AS,(memory,memory))
    start = time.monotonic()
    with (directory/'stdout').open('x') as stdout,(directory/'stderr').open('x') as stderr:
        child = subprocess.run(command,env=env,stdout=stdout,stderr=stderr,timeout=timeout,preexec_fn=bound)
    phase2.write_json(directory/'process.json',{'exit_code':child.returncode,'wall_seconds':time.monotonic()-start})
    if child.returncode:
        raise ValueError(f'{directory} exited {child.returncode}; see stderr')
    return phase2.load_json((directory/'stdout').read_text())


def comparison(actual, expected, absolute, relative):
    if actual.shape != expected.shape or actual.shape != (32512,3):
        raise ValueError('force dimensions differ')
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('nonfinite forces')
    error = np.abs(actual-expected)
    return {'components_above_limit':int(np.sum(error > absolute+relative*np.abs(expected))),
            'max_abs_error_kj_mol_nm':float(np.max(error)),
            'rms_error_kj_mol_nm':float(np.sqrt(np.mean(error**2)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path)
    parser.add_argument('--worker',choices=('coarse','fine'))
    parser.add_argument('--coordinates',type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    if args.worker:
        if args.coordinates is None:
            raise ValueError('worker requires coordinates')
        reference_worker(args.coordinates.resolve(),output,protocol[args.worker+'_grid'],
                         protocol['openmm_reference_alpha_per_nm'])
        return 0
    if args.binary is None:
        raise ValueError('binary required')
    binary = args.binary.resolve()
    if (phase2.sha(RECONSTRUCTION_PROTOCOL)!=protocol['reconstruction_protocol_sha256']
            or phase2.sha(DATA/'manifest.json')!=protocol['reconstruction_manifest_sha256']):
        raise ValueError('reconstruction protocol or manifest differs')
    reconstruction = phase2.load_json((DATA/'manifest.json').read_text())
    if reconstruction['status'] != 'reconstructed_geometry_screens_passed':
        raise ValueError('reconstructed geometry screens did not pass')
    output.mkdir(parents=True,exist_ok=False)
    report = {'schema_version':1,'status':'failed','scope':protocol['scope'],'cases':[]}
    try:
        from openmm import app
        inputs = [Path(__file__).resolve(),ROOT/'scripts/phase2.py',ROOT/'scripts/phase2_membrane_reference.py',
                  ROOT/'examples/phase2_reconstructed_frame.rs',ROOT/'Cargo.lock',PROTOCOL,
                  RECONSTRUCTION_PROTOCOL,DATA/'manifest.json',TOPOLOGY,binary,Path(app.__file__).resolve()]
        for row in reconstruction['cases']:
            path = DATA/str(row['time_ps'])/'frame.inpcrd'
            if phase2.sha(path) != row['outputs']['frame.inpcrd'] or not row['passed']:
                raise ValueError('projected coordinate bytes differ or did not pass')
            inputs.append(path)
        pins = phase2.snapshot_sources(inputs,output)
        report['input_sha256'] = pins
        for t in protocol['frames_ps']:
            case_dir = output/str(t)
            case_dir.mkdir()
            coords = DATA/str(t)/'frame.inpcrd'
            memory,timeout = protocol['address_limit_bytes'],protocol['wall_limit_seconds_per_worker']
            native = run([str(binary),str(TOPOLOGY),str(coords)],case_dir/'native',timeout,memory)
            refs = {}
            for level in ('coarse','fine'):
                ref_dir = case_dir/level
                refs[level] = run([sys.executable,str(Path(__file__).resolve()),'--worker',level,
                                   '--coordinates',str(coords),'--output',str(ref_dir)],ref_dir,timeout,memory)
            fine = np.load(case_dir/'fine/forces.npy')
            coarse = np.load(case_dir/'coarse/forces.npy')
            actual = np.asarray(native['forces_kj_mol_nm'])
            f = protocol['force_limits']
            m = protocol['mesh_convergence_limits']
            force = comparison(actual,fine,f['absolute_kj_mol_nm'],f['relative'])
            mesh = comparison(coarse,fine,m['absolute_kj_mol_nm'],m['relative'])
            case = {'time_ps':t,'force_comparison':force,'mesh_convergence':mesh,
                    'native_energy_kj_mol':native['energy_kj_mol'],
                    'reference_fine_energy_kj_mol':refs['fine']['energy_kj_mol'],
                    'native_constraint_max_relative_error':native['maximum_relative_constraint_error']}
            case['passed'] = (force['components_above_limit']==0 and mesh['components_above_limit']==0
                              and native['maximum_relative_constraint_error']<=1e-4)
            case['output_sha256'] = {str(p.relative_to(case_dir)):phase2.sha(p)
                                     for p in case_dir.rglob('*') if p.is_file()}
            report['cases'].append(case)
            phase2.write_json(case_dir/'result.json',case)
            print(json.dumps(case),flush=True)
        if any(phase2.sha(path)!=digest for path,digest in pins.items()):
            raise ValueError('comparison input changed')
        report['status'] = ('projected_frame_force_checks_passed' if all(c['passed'] for c in report['cases'])
                            else 'projected_frame_force_checks_unresolved')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json',report)
    print(json.dumps({'status':report['status'],'failure':report.get('failure')}),flush=True)
    return int(report['status']=='failed')


if __name__ == '__main__':
    raise SystemExit(main())
