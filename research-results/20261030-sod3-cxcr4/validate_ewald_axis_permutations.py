#!/usr/bin/env python3
"""Compare existing Ewald paths on axis-permuted charged synthetic cells."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import openmm as mm
from openmm import app, unit

from validate_phase02_amber_ewald import amber_topology

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
BOX = np.array([31., 33., 80.])
FRAMES = np.array([[[.12,.23,.21],[.22,.26,.25]], [[.13,.23,.11],[.35,.62,.59]]])
CHARGE = np.array([1., -1.])
PERMUTATIONS = list(itertools.permutations(range(3)))
KJ_PER_INTERNAL = 1 / ((1e-7 / 1.660538782e-27) / 6.02214179e23)
COULOMB = KJ_PER_INTERNAL / 7.197589831304046


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def amber_crd(positions, box):
    values = list(np.asarray(positions).ravel()) + [0.]*6 + list(box) + [90.]*3
    return 'Axis-permuted charged fixture\n     2\n' + ''.join(
        ''.join(f'{x:12.7f}' for x in values[i:i+6])+'\n' for i in range(0,len(values),6))


def reciprocal_half_indices(limit):
    axis = np.arange(-limit, limit+1, dtype=np.int16)
    x,y,z = np.meshgrid(axis,axis,axis,indexing='ij')
    keep = (x > 0) | ((x == 0) & (y > 0)) | ((x == 0) & (y == 0) & (z > 0))
    return np.stack((x[keep], y[keep], z[keep]),axis=1).astype(float)


def analytic(positions, box, alpha, indices, cutoff=10.):
    delta = positions[0]-positions[1]
    delta -= box*np.rint(delta/box)
    radius = float(np.linalg.norm(delta))
    if radius <= 0 or cutoff >= box.min()/2:
        raise ValueError('invalid real-space geometry')
    energy = -COULOMB*alpha/math.sqrt(math.pi)*float(CHARGE @ CHARGE)
    forces = np.zeros((2,3))
    if radius < cutoff:
        qr = COULOMB*CHARGE[0]*CHARGE[1]
        energy += qr*math.erfc(alpha*radius)/radius
        prefactor = qr*(math.erfc(alpha*radius)/radius**3 +
                         2*alpha/math.sqrt(math.pi)*math.exp(-(alpha*radius)**2)/radius**2)*10
        forces[0] += prefactor*delta
        forces[1] -= prefactor*delta
    for start in range(0,len(indices),4096):
        k = indices[start:start+4096]*(2*math.pi/box)
        k2 = np.sum(k*k,axis=1)
        factor = (4*math.pi/np.prod(box))*COULOMB*np.exp(-k2/(4*alpha*alpha))/k2
        phase = k @ positions.T
        cs, sn = np.cos(phase), np.sin(phase)
        real, imag = cs @ CHARGE, sn @ CHARGE
        energy += float(np.sum(factor*(real*real+imag*imag)))
        projections = (2*factor)[:,None]*(real[:,None]*sn-imag[:,None]*cs)
        forces += (projections.T @ k)*CHARGE[:,None]*10
    return energy, forces


def openmm_reference(positions, box):
    system = mm.System()
    system.addParticle(12.)
    system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10,0,0), mm.Vec3(0,box[1]/10,0), mm.Vec3(0,0,box[2]/10))
    nonbonded = mm.NonbondedForce()
    nonbonded.setNonbondedMethod(mm.NonbondedForce.Ewald)
    nonbonded.setCutoffDistance(1*unit.nanometer)
    nonbonded.setEwaldErrorTolerance(1e-9)
    nonbonded.setUseDispersionCorrection(False)
    for charge in CHARGE:
        nonbonded.addParticle(float(charge), 0.3, 0.)
    system.addForce(nonbonded)
    integrator = mm.VerletIntegrator(0.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads':'1'})
    context.setPositions((positions/10)*unit.nanometer)
    state = context.getState(getEnergy=True,getForces=True)
    return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)))


def within(energy, forces, expected_energy, expected_forces):
    return {'energy_error_kj_mol': float(abs(energy-expected_energy)),
            'energy_limit_kj_mol': float(0.01+1e-5*abs(expected_energy)),
            'max_force_error_kj_mol_nm': float(np.max(np.abs(forces-expected_forces))),
            'energy_passed': bool(abs(energy-expected_energy) <= 0.01+1e-5*abs(expected_energy)),
            'force_passed': bool(np.all(np.abs(forces-expected_forces) <= 0.01+1e-4*np.abs(expected_forces)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('baseline','control','work-dir','output'):
        parser.add_argument('--'+name,required=True,type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new output paths')
    paths = [Path(__file__).resolve(), ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_ewald.py',
             ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py',
             ROOT/'examples/phase2_elongated_ewald.rs', ROOT/'gumol-core/src/energy/global/ewald.rs',
             GATE/'EWALD_AXIS_AND_CONVENTION_PROTOCOL.md',GATE/'elongated-ewald-long-axis-experimental.patch',
             args.baseline,args.control]
    pins = {str(path):sha(path) for path in paths}
    args.work_dir.mkdir(parents=True)
    top = args.work_dir/'synthetic.prmtop'
    top.write_text(amber_topology())
    cube48,cube56 = reciprocal_half_indices(48),reciprocal_half_indices(56)
    env = dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENMM_CPU_THREADS='1',OPENBLAS_NUM_THREADS='1')
    report = {'schema_version':1,'kind':'axis-permuted-synthetic-ewald','status':'incomplete',
              'input_sha256':pins,'fixture_topology_sha256':sha(top),'openmm_version':mm.version.version,
              'reference': 'independent symmetric direct sum at Gumol alpha plus OpenMM CPU Ewald 1e-9',
              'cases':[],'axis_checks':[],'failure':None,
              'limitations':'Two charges, orthorhombic static cells only; no exclusions, PME, virial, dynamics or production validation.'}
    try:
        for frame, fractions in enumerate(FRAMES):
            for perm in PERMUTATIONS:
                box = BOX[list(perm)]
                positions = (fractions*BOX)[:,list(perm)]
                crd = args.work_dir/f'frame-{frame}-axis-{perm[0]}{perm[1]}{perm[2]}.inpcrd'
                crd.write_text(amber_crd(positions,box))
                om_energy,om_force = openmm_reference(positions,box)
                for accuracy in (1e-5,1e-7):
                    case = {'frame':frame,'permutation':list(perm),'accuracy':accuracy,
                            'box_angstrom':box.tolist(),'coordinates_sha256':sha(crd),'arms':{}}
                    report['cases'].append(case)
                    outputs = {}
                    for mode,binary in (('baseline',args.baseline),('long-axis-control',args.control)):
                        result = subprocess.run([str(binary.resolve()),str(top.resolve()),str(crd.resolve()),str(accuracy)],
                                                capture_output=True,text=True,env=env,timeout=60,check=True)
                        lines = result.stdout.splitlines()
                        header = lines[0].split()
                        if len(lines)!=3 or header[0]!='energy_kj_mol':
                            raise ValueError('unexpected Gumol output')
                        energy = float(header[1])
                        forces = np.asarray([[float(x) for x in line.split()] for line in lines[1:]])
                        match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)',result.stderr)
                        if match is None or forces.shape!=(2,3) or not np.isfinite(forces).all() or not math.isfinite(energy):
                            raise ValueError('invalid Gumol result')
                        outputs[mode] = (energy,forces,float(match[1]),int(match[2]))
                    if abs(outputs['baseline'][2]-outputs['long-axis-control'][2])>1e-14:
                        raise ValueError('control changed alpha')
                    alpha = outputs['baseline'][2]
                    e48,f48 = analytic(positions,box,alpha,cube48)
                    e56,f56 = analytic(positions,box,alpha,cube56)
                    case['reference'] = {'alpha_per_angstrom':alpha,'energy_kj_mol':e56,'forces_kj_mol_nm':f56.tolist(),
                        'cube48_to_56_energy_difference':abs(e56-e48),
                        'cube48_to_56_max_force_difference':float(np.max(np.abs(f56-f48))),
                        'convergence_passed':abs(e56-e48)<1e-8 and float(np.max(np.abs(f56-f48)))<1e-7,
                        'openmm_energy_kj_mol':om_energy,'openmm_forces_kj_mol_nm':om_force.tolist(),
                        'vs_openmm':within(e56,f56,om_energy,om_force)}
                    for mode,(energy,forces,_,kmax) in outputs.items():
                        case['arms'][mode] = {'energy_kj_mol':energy,'forces_kj_mol_nm':forces.tolist(),
                            'kmax':kmax,'vs_openmm':within(energy,forces,om_energy,om_force),
                            'vs_converged_sum':within(energy,forces,e56,f56)}
        for frame in range(2):
            for accuracy in (1e-5,1e-7):
                group = [c for c in report['cases'] if c['frame']==frame and c['accuracy']==accuracy]
                for mode in ('baseline','long-axis-control'):
                    origin = group[0]['arms'][mode]
                    original_force = np.asarray(origin['forces_kj_mol_nm'])
                    max_energy,max_force=0.,0.
                    for case in group:
                        arm = case['arms'][mode]
                        unrotated = np.asarray(arm['forces_kj_mol_nm'])[:,np.argsort(case['permutation'])]
                        max_energy = max(max_energy,abs(arm['energy_kj_mol']-origin['energy_kj_mol']) )
                        max_force = max(max_force,float(np.max(np.abs(unrotated-original_force))))
                    report['axis_checks'].append({'frame':frame,'accuracy':accuracy,'arm':mode,
                        'max_energy_difference_kj_mol':max_energy,'max_force_difference_kj_mol_nm':max_force,
                        'passed':max_energy<1e-8 and max_force<1e-7})
        if any(sha(Path(path)) != digest for path,digest in pins.items()):
            raise ValueError('inputs changed during run')
        reference_pass = all(c['reference']['convergence_passed'] and all(c['reference']['vs_openmm'][k] for k in ('energy_passed','force_passed')) for c in report['cases'])
        arms_pass = all(all(a['vs_openmm']['energy_passed'] and a['vs_openmm']['force_passed'] for a in c['arms'].values()) for c in report['cases'])
        report['status'] = 'passed' if reference_pass and arms_pass and all(x['passed'] for x in report['axis_checks']) else 'failed'
        report['reference_checks_passed'] = reference_pass
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type':type(error).__name__,'message':str(error)}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False)
        file.write('\n')
    print(json.dumps({'status':report['status'],'failure':report['failure'],
                      'cases':len(report['cases']),'reference_checks_passed':report.get('reference_checks_passed'),
                      'axis_checks':report['axis_checks']},indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
