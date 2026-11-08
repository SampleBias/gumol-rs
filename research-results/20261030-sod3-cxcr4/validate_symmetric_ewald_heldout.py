#!/usr/bin/env python3
"""Test a symmetric Ewald probe on held-out four-charge cells."""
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
from openmm import unit

from validate_ewald_axis_permutations import COULOMB, reciprocal_half_indices, within
from validate_phase02_amber_lj import flag
import prepare_symmetric_ewald_probe as prepare

ROOT,GATE=prepare.ROOT,prepare.GATE
CELLS=[np.array([29.,42.,91.]),np.array([37.,48.,62.])]
FRAMES=np.array([[[.10,.17,.20],[.20,.25,.24],[.57,.41,.72],[.72,.62,.27]],
                 [[.11,.37,.15],[.43,.22,.47],[.64,.68,.81],[.90,.51,.63]]])
CHARGES=np.array([1.,-1.,.5,-.5])
PERMUTATIONS=list(itertools.permutations(range(3)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def topology():
    fields=[('CHARGE',(18.2223*CHARGES).tolist(),'E'),('MASS',[12.]*4,'E'),
            ('ATOM_TYPE_INDEX',[1]*4,'I'),('NONBONDED_PARM_INDEX',[1],'I'),
            ('LENNARD_JONES_ACOEF',[0.],'E'),('LENNARD_JONES_BCOEF',[0.],'E'),
            ('AMBER_ATOM_TYPE',['CT']*4,'a')]
    return ''.join(flag(*field) for field in fields)


def coordinates(xyz,box):
    values=list(np.asarray(xyz).ravel())+[0.]*12+list(box)+[90.]*3
    return 'Held-out symmetric Ewald\n     4\n'+''.join(
        ''.join(f'{value:12.7f}' for value in values[i:i+6])+'\n' for i in range(0,len(values),6))


def independent_sum(xyz,box,alpha,indices):
    if box.min()<=20 or not np.isfinite(xyz).all():
        raise ValueError('invalid cell or coordinates')
    energy=-COULOMB*alpha/math.sqrt(math.pi)*float(CHARGES@CHARGES)
    forces=np.zeros_like(xyz)
    for i in range(len(CHARGES)):
        for j in range(i+1,len(CHARGES)):
            delta=xyz[i]-xyz[j];delta-=box*np.rint(delta/box)
            radius=float(np.linalg.norm(delta))
            if radius<=0:
                raise ValueError('overlapping charges')
            if radius<10.:
                qr=COULOMB*CHARGES[i]*CHARGES[j]
                energy+=qr*math.erfc(alpha*radius)/radius
                f=qr*(math.erfc(alpha*radius)/radius**3+2*alpha/math.sqrt(math.pi)*math.exp(-(alpha*radius)**2)/radius**2)*delta*10
                forces[i]+=f;forces[j]-=f
    for start in range(0,len(indices),4096):
        k=indices[start:start+4096]*(2*math.pi/box)
        k2=np.sum(k*k,axis=1)
        factor=4*math.pi/np.prod(box)*COULOMB*np.exp(-k2/(4*alpha*alpha))/k2
        phase=k@xyz.T;cs,sn=np.cos(phase),np.sin(phase)
        real,imag=cs@CHARGES,sn@CHARGES
        energy+=float(np.sum(factor*(real*real+imag*imag)))
        projections=(2*factor)[:,None]*(real[:,None]*sn-imag[:,None]*cs)
        forces+=(projections.T@k)*CHARGES[:,None]*10
    return energy,forces


def openmm_reference(xyz,box):
    system=mm.System()
    for _ in CHARGES:
        system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10,0,0),mm.Vec3(0,box[1]/10,0),mm.Vec3(0,0,box[2]/10))
    force=mm.NonbondedForce();force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(1*unit.nanometer);force.setEwaldErrorTolerance(1e-9);force.setUseDispersionCorrection(False)
    for q in CHARGES:
        force.addParticle(float(q),0.3,0.)
    system.addForce(force)
    integrator=mm.VerletIntegrator(0.001*unit.picoseconds)
    context=mm.Context(system,integrator,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
    context.setPositions((xyz/10)*unit.nanometer)
    state=context.getState(getEnergy=True,getForces=True)
    return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('baseline','candidate','candidate-source','work-dir','output'):
        parser.add_argument('--'+name,required=True,type=Path)
    args=parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    source=(ROOT/prepare.REL).read_text()
    if (args.candidate_source/prepare.REL).read_text()!=prepare.candidate(source):
        raise ValueError('candidate source differs from specified patch')
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        for path in (ROOT/crate/'src').rglob('*.rs'):
            rel=path.relative_to(ROOT)
            if rel!=prepare.REL and sha(path)!=sha(args.candidate_source/rel):
                raise ValueError(f'unexpected candidate source difference: {rel}')
    example=ROOT/'examples/phase2_elongated_ewald.rs'
    if sha(example)!=sha(args.candidate_source/'examples/phase2_elongated_ewald.rs'):
        raise ValueError('candidate example differs')
    inputs=[Path(__file__).resolve(),Path(prepare.__file__).resolve(),ROOT/'research-results/20261030-sod3-cxcr4/prepare_elongated_ewald_probe.py',
            ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
            ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py',
            ROOT/prepare.REL,args.candidate_source/prepare.REL,example,args.baseline,args.candidate,
            GATE/'symmetric-ewald-experimental.patch',GATE/'SYMMETRIC_EWALD_FULLSTEP_PROTOCOL.md']
    pins={str(p):sha(p) for p in inputs}
    env=dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENMM_CPU_THREADS='1',OPENBLAS_NUM_THREADS='1')
    args.work_dir.mkdir(parents=True)
    top=args.work_dir/'four-charge.prmtop';top.write_text(topology())
    k48,k56=reciprocal_half_indices(48),reciprocal_half_indices(56)
    report={'schema_version':1,'kind':'symmetric-ewald-heldout','status':'incomplete','failure':None,
            'input_sha256':pins,'topology_sha256':sha(top),'openmm_version':mm.version.version,
            'cases':[],'axis_checks':[],
            'limitations':'Small orthorhombic four-charge cells only; no force-field exceptions, triclinic geometry, virials, dynamics or production validation.'}
    try:
        for cell_index,cell in enumerate(CELLS):
            for frame,fraction in enumerate(FRAMES):
                for perm in PERMUTATIONS:
                    box=cell[list(perm)];xyz=(fraction*cell)[:,list(perm)]
                    crd=args.work_dir/f'cell-{cell_index}-frame-{frame}-axis-{perm[0]}{perm[1]}{perm[2]}.inpcrd'
                    crd.write_text(coordinates(xyz,box))
                    oe,of=openmm_reference(xyz,box)
                    for accuracy in (1e-5,1e-7):
                        case={'cell':cell_index,'frame':frame,'permutation':list(perm),'accuracy':accuracy,
                              'coordinate_sha256':sha(crd),'arms':{}}
                        report['cases'].append(case)
                        outputs={}
                        for name,binary in (('baseline',args.baseline),('symmetric-candidate',args.candidate)):
                            proc=subprocess.run([str(binary.resolve()),str(top.resolve()),str(crd.resolve()),str(accuracy)],
                                                capture_output=True,text=True,env=env,timeout=60,check=True)
                            lines=proc.stdout.splitlines();match=re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)',proc.stderr)
                            if len(lines)!=5 or lines[0].split()[0]!='energy_kj_mol' or match is None:
                                raise ValueError('invalid Gumol probe output')
                            energy=float(lines[0].split()[1]);force=np.asarray([[float(x) for x in row.split()] for row in lines[1:]])
                            if force.shape!=(4,3) or not np.isfinite(force).all() or not math.isfinite(energy):
                                raise ValueError('non-finite Gumol output')
                            outputs[name]=(energy,force,float(match[1]),int(match[2]))
                        if abs(outputs['baseline'][2]-outputs['symmetric-candidate'][2])>1e-14:
                            raise ValueError('candidate changed Ewald alpha')
                        alpha=outputs['baseline'][2]
                        e48,f48=independent_sum(xyz,box,alpha,k48)
                        e56,f56=independent_sum(xyz,box,alpha,k56)
                        reference=within(e56,f56,oe,of)
                        case['reference']={'energy_kj_mol':e56,'forces_kj_mol_nm':f56.tolist(),
                            'cube_energy_difference':abs(e56-e48),'cube_force_difference':float(np.max(np.abs(f56-f48))),
                            'converged':abs(e56-e48)<1e-8 and float(np.max(np.abs(f56-f48)))<1e-7,
                            'openmm_energy_kj_mol':oe,'openmm_forces_kj_mol_nm':of.tolist(),'vs_openmm':reference}
                        for name,(energy,force,_,kmax) in outputs.items():
                            case['arms'][name]={'alpha_per_angstrom':alpha,'kmax':kmax,'energy_kj_mol':energy,
                                'forces_kj_mol_nm':force.tolist(),'vs_openmm':within(energy,force,oe,of),
                                'vs_independent_sum':within(energy,force,e56,f56)}
        for cell in range(2):
            for frame in range(2):
                for accuracy in (1e-5,1e-7):
                    group=[x for x in report['cases'] if x['cell']==cell and x['frame']==frame and x['accuracy']==accuracy]
                    for arm in ('baseline','symmetric-candidate'):
                        first=group[0]['arms'][arm];f0=np.asarray(first['forces_kj_mol_nm']);e0=first['energy_kj_mol']
                        de=max(abs(c['arms'][arm]['energy_kj_mol']-e0) for c in group)
                        df=max(float(np.max(np.abs(np.asarray(c['arms'][arm]['forces_kj_mol_nm'])[:,np.argsort(c['permutation'])]-f0))) for c in group)
                        report['axis_checks'].append({'cell':cell,'frame':frame,'accuracy':accuracy,'arm':arm,
                            'max_energy_difference_kj_mol':de,'max_force_difference_kj_mol_nm':df,
                            'passed':de<1e-8 and df<1e-7})
        if any(sha(Path(path))!=pin for path,pin in pins.items()):
            raise ValueError('inputs changed')
        report['reference_passed']=all(c['reference']['converged'] and c['reference']['vs_openmm']['energy_passed'] and c['reference']['vs_openmm']['force_passed'] for c in report['cases'])
        for arm in ('baseline','symmetric-candidate'):
            ref_ok=all(c['arms'][arm]['vs_openmm']['energy_passed'] and c['arms'][arm]['vs_openmm']['force_passed'] for c in report['cases'])
            axis_ok=all(c['passed'] for c in report['axis_checks'] if c['arm']==arm)
            report[arm+'_passed']=ref_ok and axis_ok
        report['status']='passed' if report['reference_passed'] and report['symmetric-candidate_passed'] else 'failed'
    except Exception as error:
        report['status']='failed';report['failure']={'type':type(error).__name__,'message':str(error)}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':report['status'],'failure':report['failure'],'cases':len(report['cases']),
          'reference_passed':report.get('reference_passed'),'baseline_passed':report.get('baseline_passed'),
          'candidate_passed':report.get('symmetric-candidate_passed')},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
