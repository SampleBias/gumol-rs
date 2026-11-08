#!/usr/bin/env python3
"""Independently derive a small full-step pressure and impulse reference.

The mass-metric branch defines the proposed convention. An OpenMM projection
branch is compared at matched stages; neither validates its physical ensemble.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
CELLS=[np.array([3.1,3.3,8.]),np.array([3.6,4.,3.4])]
CONVERSION=16.60538783
TARGET=np.array([110.,110.,90.])
TAU=1.3


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spec(name):
    if name=='dimer':
        masses=np.array([12.,1.]); bonds=[(0,1,0.1)]
        template=np.array([[0.,0.,0.],[.06,.08,0.]])
        force=np.array([[11.,-4.,3.],[-11.,4.,-3.]])
        rawv=np.array([[.13,-.04,.08],[.04,.17,-.09]])
    elif name=='water':
        masses=np.array([15.9994,1.008,1.008]);oh=.09572;hh=.15139
        cos=(2*oh*oh-hh*hh)/(2*oh*oh)
        template=np.array([[0.,0.,0.],[oh,0.,0.],[oh*cos,oh*math.sqrt(1-cos*cos),0.]])
        bonds=[(0,1,oh),(0,2,oh),(1,2,hh)]
        force=np.array([[6.,-8.,3.],[-9.,2.,1.],[3.,6.,-4.]])
        rawv=np.array([[.07,-.11,.03],[.19,.04,-.08],[-.15,.06,.11]])
    else:
        raise ValueError('unknown fixture')
    return masses,bonds,template,force,rawv


def jacobian(q,bonds):
    matrix=np.zeros((len(bonds),3*len(q)))
    for k,(i,j,_) in enumerate(bonds):
        d=q[i]-q[j]
        matrix[k,3*i:3*i+3]=d
        matrix[k,3*j:3*j+3]=-d
    return matrix


def project_velocity(q,trial,masses,bonds):
    j=jacobian(q,bonds)
    inverse=np.repeat(1/masses,3)
    gram=(j*inverse)@j.T
    if np.linalg.cond(gram)>1e12:
        raise ValueError('singular velocity constraints')
    multiplier=np.linalg.solve(gram,j@trial.ravel())
    result=trial.ravel()-inverse*(j.T@multiplier)
    return result.reshape(-1,3)


def project_positions(trial,masses,bonds,template):
    total=float(masses.sum())
    center=np.sum(masses[:,None]*trial,axis=0)/total
    if len(masses)==2:
        d=trial[0]-trial[1];length=float(np.linalg.norm(d))
        if length<=1e-12:
            raise ValueError('singular dimer')
        d*=bonds[0][2]/length
        return np.array([center+masses[1]/total*d,center-masses[0]/total*d])
    fixed=template-np.sum(masses[:,None]*template,axis=0)/total
    covariance=(fixed*masses[:,None]).T@(trial-center)
    u,s,vt=np.linalg.svd(covariance)
    if s[1]<=1e-12:
        raise ValueError('degenerate water projection')
    diagonal=np.diag([1.,1.,np.linalg.det(u@vt)])
    return fixed@u@diagonal@vt+center


class OpenMMProjector:
    def __init__(self,masses,bonds,h):
        self.system=mm.System()
        for mass in masses:
            self.system.addParticle(float(mass)*unit.dalton)
        for i,j,length in bonds:
            self.system.addConstraint(i,j,length*unit.nanometer)
        self.integrator=mm.VerletIntegrator(h*unit.picoseconds)
        self.context=mm.Context(self.system,self.integrator,mm.Platform.getPlatformByName('Reference'))

    def positions(self,trial):
        self.context.setPositions(trial*unit.nanometer)
        self.context.applyConstraints(1e-12)
        return np.asarray(self.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer))

    def velocities(self,q,trial):
        self.context.setPositions(q*unit.nanometer)
        self.context.setVelocities(trial*unit.nanometer/unit.picosecond)
        self.context.applyVelocityConstraints(1e-12)
        return np.asarray(self.context.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond))


def whole_from_wrapped(wrapped,box):
    q=np.empty_like(wrapped);q[0]=wrapped[0]
    for i in range(1,len(wrapped)):
        fractional=(wrapped[i]-wrapped[0])/box
        if np.any(np.abs(np.abs(fractional-np.rint(fractional))-.5)<1e-10):
            raise ValueError('ambiguous periodic image')
        q[i]=q[0]+box*(fractional-np.rint(fractional))
    return q


def molecular_moment(q,impulse,masses,h):
    center=np.sum(masses[:,None]*q,axis=0)/masses.sum()
    raw=(q-center).T@impulse/h
    return (raw+raw.T)/2


def full_step(state,masses,bonds,template,force,h,kappa,projector=None):
    q,v,box,previous_pressure=(state[k] for k in ('q','v','box','previous_pressure'))
    def position(x):
        return projector.positions(x) if projector else project_positions(x,masses,bonds,template)
    def velocity(x,u):
        return projector.velocities(x,u) if projector else project_velocity(x,u,masses,bonds)
    velocity_trial=v+0.5*h*force/masses[:,None]
    va=velocity(q,velocity_trial)
    ja=masses[:,None]*(va-velocity_trial)
    qd=q+h*va
    qp=position(qd)
    jd=masses[:,None]*(qp-qd)/h
    vh=va+(qp-qd)/h
    if previous_pressure is None:
        scale=np.ones(3)
    else:
        pressure=np.diag(previous_pressure)
        lateral=(pressure[0]+pressure[1])/2
        scale=1-kappa*h/(3*TAU)*(TARGET-np.array([lateral,lateral,pressure[2]]))
    if not np.isfinite(scale).all() or np.min(scale)<=0:
        raise ValueError('invalid cell scale')
    newbox=box*scale
    affine=qp*scale
    qplus=position(affine)
    js=masses[:,None]*(qplus-affine)/h
    vh+=(qplus-affine)/h
    vbtrial=vh+0.5*h*force/masses[:,None]
    vplus=velocity(qplus,vbtrial)
    jb=masses[:,None]*(vplus-vbtrial)
    impulses={'A':ja,'D':jd,'S':js,'B':jb}
    anchors={'A':q,'D':qp,'S':qplus,'B':qplus}
    moments={key:molecular_moment(anchors[key],impulses[key],masses,h) for key in impulses}
    kinetic=(vplus*masses[:,None]).T@vplus
    center=np.sum(masses[:,None]*qplus,axis=0)/masses.sum()
    physical=(qplus-center).T@force
    physical=(physical+physical.T)/2
    pressure=(kinetic+physical+sum(moments.values()))/np.prod(newbox)*CONVERSION
    if not np.isfinite(pressure).all():
        raise ValueError('invalid pressure')
    return {'q':qplus,'v':vplus,'box':newbox,'previous_pressure':pressure,
            'scale':scale,'impulses':impulses,'anchors':anchors,'moments':moments,
            'kinetic':kinetic,'physical':physical,'pressure':pressure,
            'q_drift':qd,'q_projected':qp,'q_affine':affine,'v_after_first_projection':va}


def residuals(state,masses,bonds,force,initial_v,h):
    q,v=state['q'],state['v']
    length=max(abs(np.linalg.norm(q[i]-q[j])-d) for i,j,d in bonds)
    radial=max(abs(float((q[i]-q[j])@(v[i]-v[j]))) for i,j,_ in bonds)
    net=max(float(np.max(np.abs(np.sum(value,axis=0)))) for value in state['impulses'].values())
    all_impulses=sum(state['impulses'].values())
    momentum=float(np.max(np.abs(all_impulses-(masses[:,None]*(v-initial_v)-h*force))))
    strain=np.array([[.31,-.12,.05],[-.12,-.21,.08],[.05,.08,.17]])
    eps=1e-6;work_error=0.
    for name,impulse in state['impulses'].items():
        anchor=state['anchors'][name]
        center=np.sum(masses[:,None]*anchor,axis=0)/masses.sum()
        displacement=(anchor-center)@strain.T
        plus=anchor+eps*displacement;minus=anchor-eps*displacement
        work=float(np.sum(impulse*(plus-minus))/(2*eps*h))
        work_error=max(work_error,abs(work-float(np.sum(state['moments'][name]*strain))))
    return {'bond_error_nm':float(length),'radial_velocity_nm2_ps':float(radial),
            'max_net_impulse_dalton_nm_ps':net,'momentum_balance_dalton_nm_ps':momentum,
            'virtual_work_error_kj_mol':work_error}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('output exists')
    paths=[Path(__file__).resolve(),GATE/'SYMMETRIC_EWALD_FULLSTEP_PROTOCOL.md',
           GATE/'POSTSCALE_IMPULSE_CONVENTION_V1.md',Path(mm.__file__).resolve(),Path(mm._openmm.__file__).resolve()]
    pins={str(p):sha(p) for p in paths}
    report={'schema_version':1,'kind':'fullstep-pressure-reference','status':'incomplete',
            'failure':None,'input_sha256':pins,'openmm_version':mm.version.version,'numpy_version':np.__version__,
            'cases':[],'limitations':'OpenMM independently checks projections, not the proposed pressure formula or ensemble; constant balanced synthetic forces and two steps only.'}
    try:
        for name in ('dimer','water'):
            masses,bonds,template,force,rawv=spec(name)
            for cell_index,box in enumerate(CELLS):
                for h in (.001,.002):
                    for kappa in (0.,.003):
                        centered=template-np.sum(masses[:,None]*template,axis=0)/masses.sum()
                        initial=np.array([box[0]-.04,.31*box[1],.45*box[2]])+centered
                        q0=whole_from_wrapped(np.mod(initial,box),box)
                        v0=project_velocity(q0,rawv,masses,bonds)
                        seed={'q':q0,'v':v0,'box':box.copy(),'previous_pressure':None}
                        analytical=seed;reference=seed
                        projector=OpenMMProjector(masses,bonds,h)
                        item={'molecule':name,'cell':cell_index,'timestep_fs':h*1000,'compressibility_per_bar':kappa,
                              'crosses_original_boundary':bool(np.any(initial<0) or np.any(initial>=box)),
                              'nonzero_force':bool(np.max(np.abs(force))>1),'nonzero_velocity':bool(np.max(np.abs(v0))>0.01),
                              'steps':[]}
                        report['cases'].append(item)
                        for step in range(2):
                            previous_a=analytical;previous_r=reference
                            analytical=full_step(previous_a,masses,bonds,template,force,h,kappa)
                            reference=full_step(previous_r,masses,bonds,template,force,h,kappa,projector)
                            ar=residuals(analytical,masses,bonds,force,previous_a['v'],h)
                            rr=residuals(reference,masses,bonds,force,previous_r['v'],h)
                            max_imp=max(float(np.max(np.abs(analytical['impulses'][key]-reference['impulses'][key]))) for key in ('A','D','S','B'))
                            max_moment=max(float(np.max(np.abs(analytical['moments'][key]-reference['moments'][key]))) for key in ('A','D','S','B'))
                            errors={'position_nm':float(np.max(np.abs(analytical['q']-reference['q']))),
                                    'velocity_nm_ps':float(np.max(np.abs(analytical['v']-reference['v']))),
                                    'impulse_dalton_nm_ps':max_imp,'moment_kj_mol':max_moment,
                                    'pressure_bar':float(np.max(np.abs(analytical['pressure']-reference['pressure'])))}
                            checks={'position':errors['position_nm']<1e-9,'velocity':errors['velocity_nm_ps']<1e-7,
                                    'impulse':errors['impulse_dalton_nm_ps']<1e-6,'pressure':errors['pressure_bar']<1e-4,
                                    'bond':max(ar['bond_error_nm'],rr['bond_error_nm'])<1e-9,
                                    'radial':max(ar['radial_velocity_nm2_ps'],rr['radial_velocity_nm2_ps'])<1e-9,
                                    'net_impulse':max(ar['max_net_impulse_dalton_nm_ps'],rr['max_net_impulse_dalton_nm_ps'])<1e-9,
                                    'momentum_balance':max(ar['momentum_balance_dalton_nm_ps'],rr['momentum_balance_dalton_nm_ps'])<1e-9,
                                    'virtual_work':max(ar['virtual_work_error_kj_mol'],rr['virtual_work_error_kj_mol'])<1e-8}
                            def encode(state):
                                return {key:({k:v.tolist() for k,v in state[key].items()} if key in ('impulses','anchors','moments') else state[key].tolist())
                                        for key in ('q','v','box','scale','impulses','anchors','moments','kinetic','physical','pressure','q_drift','q_projected','q_affine','v_after_first_projection')}
                            item['steps'].append({'step':step+1,'mass_metric':encode(analytical),'openmm':encode(reference),
                                                  'mass_metric_residuals':ar,'openmm_residuals':rr,'errors':errors,'checks':checks})
                        last=analytical['scale']
                        item['scale_check']=bool(np.max(np.abs(last-1))<1e-14 if kappa==0 else np.max(np.abs(last-1))>1e-12)
                        item['passed']=bool(item['crosses_original_boundary'] and item['nonzero_force'] and item['nonzero_velocity'] and item['scale_check'] and all(all(s['checks'].values()) for s in item['steps']))
        if len(report['cases'])!=16 or any(sha(Path(p))!=digest for p,digest in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status']='passed' if all(x['passed'] for x in report['cases']) else 'failed'
    except Exception as error:
        report['status']='failed';report['failure']={'type':type(error).__name__,'message':str(error)}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':report['status'],'failure':report['failure'],'cases':len(report['cases']),
          'failed_cases':[(x['molecule'],x['cell'],x['timestep_fs'],x['compressibility_per_bar']) for x in report['cases'] if not x.get('passed')]},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
