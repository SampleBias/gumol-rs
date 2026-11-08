#!/usr/bin/env python3
"""Prospectively test a reciprocal-rule probe on new six-charge cells."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import time

import numpy as np
import openmm as mm
from openmm import unit

from validate_ewald_axis_permutations import COULOMB,reciprocal_half_indices,within
from validate_phase02_amber_lj import flag
import prepare_reciprocal_rule_probe as prepare

ROOT,GATE=prepare.ROOT,prepare.GATE
CELLS=[np.array([32.,49.,104.]),np.array([35.,38.,75.]),np.array([40.,51.,64.])]
CHARGES=np.array([1.,-1.,.75,-.75,.25,-.25])
PERMUTATIONS=list(itertools.permutations(range(3)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frame(cell,index):
    if index==0:
        fractions=np.array([[.11,.19,.31],[.22,.22,.31],[.45,.34,.57],
                            [.51,.41,.61],[.76,.78,.83],[.86,.84,.80]])
        return fractions*cell
    if index==1:
        a=np.array([.2*cell[0],.15*cell[1],.2*cell[2]])
        c=np.array([.66*cell[0],.68*cell[1],.72*cell[2]])
        return np.array([a,a+[9.9,0,0],c,c+[0,10.1,0],
                         [.1*cell[0],.82*cell[1],.48*cell[2]],
                         [.46*cell[0],.91*cell[1],.83*cell[2]]])
    raise ValueError('invalid frame')


def topology():
    fields=[('CHARGE',(18.2223*CHARGES).tolist(),'E'),('MASS',[12.]*6,'E'),
            ('ATOM_TYPE_INDEX',[1]*6,'I'),('NONBONDED_PARM_INDEX',[1],'I'),
            ('LENNARD_JONES_ACOEF',[0.],'E'),('LENNARD_JONES_BCOEF',[0.],'E'),
            ('AMBER_ATOM_TYPE',['CT']*6,'a')]
    return ''.join(flag(*field) for field in fields)


def coordinates(xyz,box):
    values=list(np.asarray(xyz).ravel())+[0.]*18+list(box)+[90.]*3
    return 'Prospective reciprocal-rule fixture\n     6\n'+''.join(
        ''.join(f'{value:12.7f}' for value in values[i:i+6])+'\n' for i in range(0,len(values),6))


def direct_sum(xyz,box,alpha,indices):
    if box.min()<=20 or not np.isfinite(xyz).all():
        raise ValueError('invalid geometry')
    energy=-COULOMB*alpha/math.sqrt(math.pi)*float(CHARGES@CHARGES)
    forces=np.zeros_like(xyz)
    for i in range(len(CHARGES)):
        for j in range(i+1,len(CHARGES)):
            delta=xyz[i]-xyz[j];delta-=box*np.rint(delta/box)
            radius=float(np.linalg.norm(delta))
            if radius<2:
                raise ValueError('fixture has very close particles')
            if radius<10:
                qr=COULOMB*CHARGES[i]*CHARGES[j]
                energy+=qr*math.erfc(alpha*radius)/radius
                force=qr*(math.erfc(alpha*radius)/radius**3+2*alpha/math.sqrt(math.pi)*math.exp(-(alpha*radius)**2)/radius**2)*delta*10
                forces[i]+=force;forces[j]-=force
    for start in range(0,len(indices),4096):
        k=indices[start:start+4096]*(2*math.pi/box)
        k2=np.sum(k*k,axis=1)
        factor=4*math.pi/np.prod(box)*COULOMB*np.exp(-k2/(4*alpha*alpha))/k2
        phase=k@xyz.T;cs,sn=np.cos(phase),np.sin(phase)
        real,imag=cs@CHARGES,sn@CHARGES
        energy+=float(np.sum(factor*(real*real+imag*imag)))
        forces+=((2*factor)[:,None]*(real[:,None]*sn-imag[:,None]*cs)).T@k*CHARGES[:,None]*10
    return energy,forces


def openmm_reference(xyz,box):
    system=mm.System()
    for _ in CHARGES:
        system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10,0,0),mm.Vec3(0,box[1]/10,0),mm.Vec3(0,0,box[2]/10))
    force=mm.NonbondedForce();force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(1*unit.nanometer);force.setEwaldErrorTolerance(1e-10);force.setUseDispersionCorrection(False)
    for charge in CHARGES:
        force.addParticle(float(charge),.3,0.)
    system.addForce(force)
    integrator=mm.VerletIntegrator(.001*unit.picoseconds)
    context=mm.Context(system,integrator,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
    context.setPositions((xyz/10)*unit.nanometer)
    state=context.getState(getEnergy=True,getForces=True)
    return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('baseline','candidate','candidate-source','work-dir','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    original=(ROOT/prepare.REL).read_text()
    if (args.candidate_source/prepare.REL).read_text()!=prepare.candidate(original):
        raise ValueError('candidate source differs')
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        for path in (ROOT/crate/'src').rglob('*.rs'):
            rel=path.relative_to(ROOT)
            if rel!=prepare.REL and sha(path)!=sha(args.candidate_source/rel):
                raise ValueError(f'unexpected source difference: {rel}')
    example=ROOT/'examples/phase2_elongated_ewald.rs'
    if sha(example)!=sha(args.candidate_source/'examples/phase2_elongated_ewald.rs'):
        raise ValueError('candidate example differs')
    inputs=[Path(__file__).resolve(),Path(prepare.__file__).resolve(),
            ROOT/'research-results/20261030-sod3-cxcr4/prepare_symmetric_ewald_probe.py',
            ROOT/'research-results/20261030-sod3-cxcr4/prepare_elongated_ewald_probe.py',
            ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
            ROOT/'research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py',
            ROOT/prepare.REL,args.candidate_source/prepare.REL,example,args.baseline,args.candidate,
            GATE/'reciprocal-rule-experimental.patch',GATE/'RECIPROCAL_RULE_WATER_PRECISION_PROTOCOL.md']
    pins={str(path):sha(path) for path in inputs}
    env=dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENMM_CPU_THREADS='1',OPENBLAS_NUM_THREADS='1')
    args.work_dir.mkdir(parents=True)
    top=args.work_dir/'six-charge.prmtop';top.write_text(topology())
    indices64,indices80=reciprocal_half_indices(64),reciprocal_half_indices(80)
    report={'schema_version':1,'kind':'reciprocal-rule-prospective','status':'incomplete','failure':None,
            'input_sha256':pins,'topology_sha256':sha(top),'openmm_version':mm.version.version,
            'cases':[],'reference_cases':[],'axis_checks':[],
            'limitations':'Heuristic with 96-index diagnostic cap, six neutral particles and orthorhombic static cells only; not a rigorous bound or production validation.'}
    try:
        for cell_index,cell in enumerate(CELLS):
            for frame_index in (0,1):
                original_xyz=frame(cell,frame_index)
                if frame_index==1 and (abs(np.linalg.norm(original_xyz[0]-original_xyz[1])-9.9)>1e-12 or abs(np.linalg.norm(original_xyz[2]-original_xyz[3])-10.1)>1e-12):
                    raise ValueError('cutoff-edge geometry differs')
                for perm in PERMUTATIONS:
                    box=cell[list(perm)];xyz=original_xyz[:,list(perm)]
                    crd=args.work_dir/f'cell-{cell_index}-frame-{frame_index}-axis-{perm[0]}{perm[1]}{perm[2]}.inpcrd'
                    crd.write_text(coordinates(xyz,box))
                    oe,of=openmm_reference(xyz,box)
                    for accuracy in (1e-5,1e-7):
                        case={'cell':cell_index,'frame':frame_index,'permutation':list(perm),'accuracy':accuracy,
                              'coordinate_sha256':sha(crd),'arms':{}}
                        report['cases'].append(case)
                        for name,binary in (('symmetric-control',args.baseline),('reciprocal-rule',args.candidate)):
                            start=time.monotonic()
                            proc=subprocess.run([str(binary.resolve()),str(top.resolve()),str(crd.resolve()),str(accuracy)],
                                                capture_output=True,text=True,env=env,timeout=120,check=True)
                            elapsed=time.monotonic()-start
                            lines=proc.stdout.splitlines();match=re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)',proc.stderr)
                            if len(lines)!=7 or lines[0].split()[0]!='energy_kj_mol' or match is None:
                                raise ValueError('invalid Gumol probe output')
                            energy=float(lines[0].split()[1]);force=np.array([[float(x) for x in line.split()] for line in lines[1:]])
                            alpha=float(match[1]);kmax=int(match[2])
                            if force.shape!=(6,3) or not np.isfinite(force).all() or not math.isfinite(energy):
                                raise ValueError('invalid Gumol result')
                            if name=='reciprocal-rule':
                                minimum=math.ceil(alpha*max(box)*math.sqrt(-math.log(accuracy))/math.pi)+2
                                if alpha+1e-14<math.sqrt(-math.log(accuracy))/10 or kmax<minimum or kmax>96:
                                    raise ValueError('candidate rule or budget differs')
                            case['arms'][name]={'alpha_per_angstrom':alpha,'kmax':kmax,'elapsed_seconds':elapsed,
                                'energy_kj_mol':energy,'forces_kj_mol_nm':force.tolist(),'vs_openmm':within(energy,force,oe,of)}
                        case['openmm']={'energy_kj_mol':oe,'forces_kj_mol_nm':of.tolist()}
                        if perm in ((0,1,2),(1,2,0)):
                            alpha=case['arms']['reciprocal-rule']['alpha_per_angstrom']
                            e64,f64=direct_sum(xyz,box,alpha,indices64)
                            e80,f80=direct_sum(xyz,box,alpha,indices80)
                            report['reference_cases'].append({'cell':cell_index,'frame':frame_index,'permutation':list(perm),'accuracy':accuracy,
                                'cube_energy_difference':abs(e80-e64),'cube_force_difference':float(np.max(np.abs(f80-f64))),
                                'converged':abs(e80-e64)<1e-8 and float(np.max(np.abs(f80-f64)))<1e-7,
                                'vs_openmm':within(e80,f80,oe,of),'energy_kj_mol':e80,'forces_kj_mol_nm':f80.tolist()})
        for cell in range(3):
            for frame_index in range(2):
                for accuracy in (1e-5,1e-7):
                    group=[x for x in report['cases'] if x['cell']==cell and x['frame']==frame_index and x['accuracy']==accuracy]
                    for arm in ('symmetric-control','reciprocal-rule'):
                        first=group[0]['arms'][arm];e0=first['energy_kj_mol'];f0=np.asarray(first['forces_kj_mol_nm'])
                        de=max(abs(x['arms'][arm]['energy_kj_mol']-e0) for x in group)
                        df=max(float(np.max(np.abs(np.asarray(x['arms'][arm]['forces_kj_mol_nm'])[:,np.argsort(x['permutation'])]-f0))) for x in group)
                        report['axis_checks'].append({'cell':cell,'frame':frame_index,'accuracy':accuracy,'arm':arm,
                            'max_energy_difference_kj_mol':de,'max_force_difference_kj_mol_nm':df,
                            'passed':de<1e-8 and df<1e-7})
        if len(report['cases'])!=72 or len(report['reference_cases'])!=24 or any(sha(Path(p))!=h for p,h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['reference_passed']=all(c['converged'] and c['vs_openmm']['energy_passed'] and c['vs_openmm']['force_passed'] for c in report['reference_cases'])
        for arm in ('symmetric-control','reciprocal-rule'):
            accuracy_ok=all(c['arms'][arm]['vs_openmm']['energy_passed'] and c['arms'][arm]['vs_openmm']['force_passed'] for c in report['cases'])
            axis_ok=all(c['passed'] for c in report['axis_checks'] if c['arm']==arm)
            report[arm+'_passed']=accuracy_ok and axis_ok
        report['status']='passed' if report['reference_passed'] and report['reciprocal-rule_passed'] else 'failed'
    except Exception as error:
        report['status']='failed';report['failure']={'type':type(error).__name__,'message':str(error)}
    report['resources']={'max_self_rss_kib_linux':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                         'max_child_rss_kib_linux':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                         'scope':'largest per-process RSS; not concurrent aggregate'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':report['status'],'failure':report['failure'],'cases':len(report['cases']),
        'reference_cases':len(report['reference_cases']),'reference_passed':report.get('reference_passed'),
        'control_passed':report.get('symmetric-control_passed'),'candidate_passed':report.get('reciprocal-rule_passed'),
        'resources':report['resources']},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
