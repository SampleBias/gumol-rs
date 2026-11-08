#!/usr/bin/env python3
"""Prospective additional synthetic checks of the isolated revised Ewald rule."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

import numpy as np
import openmm as mm
from openmm import unit

import validate_reciprocal_rule as base
from validate_ewald_axis_permutations import reciprocal_half_indices, within

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
CELLS = (np.array([37.,46.,92.]), np.array([44.,59.,67.]))
CHARGES = (np.array([.9,-.9,.5,-.5,.2,-.2]), np.array([1.,-.6,-.4,.6,-.35,-.25]))
PERMS = ((0,1,2),(1,2,0))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference(xyz, box, charges):
    system = mm.System()
    for _ in charges:
        system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10,0,0),mm.Vec3(0,box[1]/10,0),mm.Vec3(0,0,box[2]/10))
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(1*unit.nanometer)
    force.setEwaldErrorTolerance(1e-10)
    force.setUseDispersionCorrection(False)
    for charge in charges:
        force.addParticle(float(charge), .3, 0.)
    system.addForce(force)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions((xyz/10)*unit.nanometer)
    state = context.getState(getEnergy=True,getForces=True)
    return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('old-binary','new-binary','prior','heldout','work-dir','output'):
        parser.add_argument('--'+name,required=True,type=Path)
    args=parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    previous=json.loads(args.prior.read_text()); heldout=json.loads(args.heldout.read_text())
    for report,binary in ((previous,args.old_binary),(heldout,args.new_binary)):
        if report['status']!='passed' or report['input_sha256'].get(str(binary))!=sha(binary):
            raise ValueError('binary identity differs')
    paths=[args.old_binary,args.new_binary,args.prior,args.heldout,Path(__file__).resolve(),
           Path(base.__file__).resolve(),ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
           ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py',
           GATE/'EWALD_REVISED_SYNTHETIC_PROTOCOL.md']
    pins={str(p):sha(p) for p in paths}
    env=dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    args.work_dir.mkdir(parents=True)
    indices64,indices80=reciprocal_half_indices(64),reciprocal_half_indices(80)
    cases=[]
    failure=None
    try:
        for cell_id,cell in enumerate(CELLS):
            for charge_id,charges in enumerate(CHARGES):
                base.CHARGES=charges
                top=args.work_dir/f'charge-{charge_id}.prmtop'
                if not top.exists():
                    top.write_text(base.topology())
                for frame_id in (0,1):
                    for perm in PERMS:
                        xyz=base.frame(cell,frame_id)[:,list(perm)]
                        box=cell[list(perm)]
                        crd=args.work_dir/f'cell-{cell_id}-charge-{charge_id}-frame-{frame_id}-axis-{perm[0]}{perm[1]}{perm[2]}.inpcrd'
                        crd.write_text(base.coordinates(xyz,box))
                        oe,of=reference(xyz,box,charges)
                        case={'cell':cell_id,'charge':charge_id,'frame':frame_id,'permutation':perm,
                              'topology_sha256':sha(top),'coordinates_sha256':sha(crd),
                              'reference':{'energy_kj_mol':oe,'forces_kj_mol_nm':of.tolist()},'arms':{}}
                        cases.append(case)
                        for name,binary in (('old',args.old_binary),('revised',args.new_binary)):
                            started=time.monotonic()
                            proc=subprocess.run([str(binary.resolve()),str(top.resolve()),str(crd.resolve()),'1e-5'],
                                                env=env,capture_output=True,text=True,timeout=120,check=True)
                            lines=proc.stdout.splitlines()
                            match=re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)',proc.stderr)
                            if len(lines)!=7 or match is None or lines[0].split()[0]!='energy_kj_mol':
                                raise ValueError('invalid diagnostic output')
                            energy=float(lines[0].split()[1])
                            forces=np.array([[float(x) for x in line.split()] for line in lines[1:]])
                            if not np.all(np.isfinite(forces)) or not np.isfinite(energy):
                                raise ValueError('nonfinite candidate')
                            case['arms'][name]={'alpha':float(match[1]),'kmax':int(match[2]),
                                'seconds':time.monotonic()-started,'energy_kj_mol':energy,
                                'forces_kj_mol_nm':forces.tolist(),'vs_reference':within(energy,forces,oe,of)}
                        alpha=case['arms']['revised']['alpha']
                        e64,f64=base.direct_sum(xyz,box,alpha,indices64)
                        e80,f80=base.direct_sum(xyz,box,alpha,indices80)
                        case['independent_sum']={'energy_kj_mol':e80,'forces_kj_mol_nm':f80.tolist(),
                            'cube_energy_difference':abs(e80-e64),'cube_force_difference':float(np.max(np.abs(f80-f64))),
                            'vs_reference':within(e80,f80,oe,of)}
        if any(sha(Path(p))!=h for p,h in pins.items()):
            raise ValueError('inputs changed')
    except Exception as error:
        failure={'type':type(error).__name__,'message':str(error)}
    axis=[]
    if failure is None:
        for ci in range(2):
            for qi in range(2):
                for fi in range(2):
                    group=[c for c in cases if (c['cell'],c['charge'],c['frame'])==(ci,qi,fi)]
                    a,b=(c['arms']['revised'] for c in group)
                    de=abs(a['energy_kj_mol']-b['energy_kj_mol'])
                    df=float(np.max(np.abs(np.asarray(a['forces_kj_mol_nm'])-
                                           np.asarray(b['forces_kj_mol_nm'])[:,np.argsort(PERMS[1])])))
                    axis.append({'cell':ci,'charge':qi,'frame':fi,'energy_difference':de,
                                 'max_force_difference':df,'passed':de<1e-8 and df<1e-7})
    def good(comparison):
        return comparison['energy_passed'] and comparison['force_passed']
    passed=(failure is None and len(cases)==16 and len(axis)==8 and all(x['passed'] for x in axis) and
            all(good(c['arms']['revised']['vs_reference']) and good(c['independent_sum']['vs_reference']) and
                c['independent_sum']['cube_energy_difference']<1e-8 and
                c['independent_sum']['cube_force_difference']<1e-7 for c in cases))
    report={'schema_version':1,'kind':'prospective-revised-ewald-synthetic','status':'passed' if passed else 'failed',
            'failure':failure,'input_sha256':pins,'openmm_version':mm.version.version,'cases':cases,'axis_checks':axis,
            'limitations':'New cells and charges with reused geometry templates; synthetic static systems only.'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':report['status'],'failure':failure,'cases':len(cases),'axis_checks':len(axis)},indent=2))
    if not passed:
        raise SystemExit(1)


if __name__=='__main__':
    main()
