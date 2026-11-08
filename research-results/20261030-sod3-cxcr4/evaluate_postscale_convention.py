#!/usr/bin/env python3
"""Check a proposed post-scale dimer convention against OpenMM projections."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
BOX = np.array([3.1, 3.3, 8.0])  # nm
STEP = 0.002  # ps
LENGTH = 0.1  # nm
PRESSURE_CONVERSION = 16.60538783  # bar nm^3 per kJ/mol


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def initial(masses, direction):
    direction = LENGTH*np.asarray(direction)/np.linalg.norm(direction)
    center = np.array([3.07, 1.1, 4.0])
    m1,m2 = masses
    q = np.array([center + m2/(m1+m2)*direction, center - m1/(m1+m2)*direction])
    relative = np.cross(direction/LENGTH, np.array([0.17,-0.23,0.31]))
    velocity_center = np.array([0.15,-0.11,0.07])
    v = np.array([velocity_center + m2/(m1+m2)*relative,
                  velocity_center - m1/(m1+m2)*relative])
    return q,v


def whole(wrapped,box):
    delta = wrapped[0]-wrapped[1]
    frac = delta/box
    if np.any(np.abs(np.abs(frac-np.rint(frac))-0.5)<1e-10):
        raise ValueError('ambiguous periodic image')
    delta -= box*np.rint(frac)
    return np.array([wrapped[0],wrapped[0]-delta])


def closed_projection(affine,trial,masses,step):
    m1,m2 = masses
    center = (m1*affine[0]+m2*affine[1])/(m1+m2)
    delta = affine[0]-affine[1]
    norm = np.linalg.norm(delta)
    if norm <= 0:
        raise ValueError('singular dimer')
    bond = LENGTH*delta/norm
    q = np.array([center + m2/(m1+m2)*bond,center - m1/(m1+m2)*bond])
    displaced = (q-affine)/step
    vstar = trial+displaced
    relative = vstar[0]-vstar[1]
    radial = bond*np.dot(bond,relative)/(LENGTH*LENGTH)
    v = np.array([vstar[0]-m2/(m1+m2)*radial,vstar[1]+m1/(m1+m2)*radial])
    return q,v,vstar


def ledger(affine,q,trial,v,vstar,masses,step,box):
    masses=np.asarray(masses)[:,None]
    position_impulse = masses*(q-affine)/step
    velocity_impulse = masses*(v-vstar)
    center=np.sum(masses*q,axis=0)/np.sum(masses)
    moment=np.zeros((3,3))
    for lever,impulse in zip(q-center,position_impulse+velocity_impulse):
        moment += np.outer(lever,impulse)
    pressure=(moment+moment.T)/2/step/np.prod(box)*PRESSURE_CONVERSION
    return position_impulse,velocity_impulse,pressure


def openmm_projection(affine,trial,masses,step):
    system=mm.System()
    for mass in masses:
        system.addParticle(float(mass)*unit.dalton)
    system.addConstraint(0,1,LENGTH*unit.nanometer)
    integrator=mm.VerletIntegrator(step*unit.picoseconds)
    context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
    context.setPositions(affine*unit.nanometer)
    context.applyConstraints(1e-12)
    q=np.asarray(context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    vstar=trial+(q-affine)/step
    context.setVelocities(vstar*unit.nanometer/unit.picosecond)
    context.applyVelocityConstraints(1e-12)
    v=np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond))
    return q,v,vstar


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    paths=[Path(__file__).resolve(), GATE/'EWALD_AXIS_AND_CONVENTION_PROTOCOL.md',
           GATE/'POSTSCALE_IMPULSE_CONVENTION_V1.md', Path(mm.__file__).resolve(),
           Path(mm._openmm.__file__).resolve()]
    pins={str(path):sha(path) for path in paths}
    report={'schema_version':1,'kind':'postscale-convention-dimer-identity-check',
            'status':'incomplete','failure':None,'input_sha256':pins,'openmm_version':mm.version.version,
            'numpy_version':np.__version__,'cases':[],
            'limitations':'Only an isolated post-scale dimer stage; OpenMM independently checks the projections, while the proposed pressure ledger is an algebraic definition and has no independent physical validation.'}
    try:
        for masses in ([12.,1.],[16.,1.]):
            for direction in ([-0.06,0.08,0.], [0.05,0.04,0.0768]):
                original,v0=initial(masses,direction)
                wrapped=np.mod(original,BOX)
                unwrapped=whole(wrapped,BOX)
                if not np.allclose(unwrapped,original,atol=1e-12):
                    raise ValueError('fixture image reconstruction differs')
                for scale in ([1.,1.,1.],[0.98,1.01,1.003],[1.015,0.99,1.]):
                    scale=np.array(scale)
                    affine=unwrapped*scale
                    box=BOX*scale
                    q,v,vstar=closed_projection(affine,v0,masses,STEP)
                    jpos,jvel,pressure=ledger(affine,q,v0,v,vstar,masses,STEP,box)
                    rq,rv,rvstar=openmm_projection(affine,v0,masses,STEP)
                    rjpos,rjvel,rpressure=ledger(affine,rq,v0,rv,rvstar,masses,STEP,box)
                    translation=np.array([1.,-2.,1.])*BOX
                    ta=(unwrapped+translation)*scale
                    tq,tv,tstar=closed_projection(ta,v0,masses,STEP)
                    tjpos,tjvel,tpressure=ledger(ta,tq,v0,tv,tstar,masses,STEP,box)
                    permutation_errors=[]
                    for perm in itertools.permutations(range(3)):
                        perm=list(perm);inv=np.argsort(perm)
                        pq,pv,pstar=closed_projection(affine[:,perm],v0[:,perm],masses,STEP)
                        _,_,pp=ledger(affine[:,perm],pq,v0[:,perm],pv,pstar,masses,STEP,box[perm])
                        permutation_errors.append(max(float(np.max(np.abs(pq[:,inv]-q))),
                                                      float(np.max(np.abs(pv[:,inv]-v))),
                                                      float(np.max(np.abs(pp[np.ix_(inv,inv)]-pressure)))))
                    position_error=float(np.max(np.abs(q-rq)))
                    velocity_error=float(np.max(np.abs(v-rv)))
                    impulse_error=max(float(np.max(np.abs(jpos-rjpos))),float(np.max(np.abs(jvel-rjvel))))
                    pressure_error=float(np.max(np.abs(pressure-rpressure)))
                    net_impulse=max(float(np.max(np.abs(np.sum(jpos,axis=0)))),float(np.max(np.abs(np.sum(jvel,axis=0)))))
                    translation_error=max(float(np.max(np.abs((tq-ta)-(q-affine)))),float(np.max(np.abs(tv-v))),
                                          float(np.max(np.abs(tjpos-jpos))),float(np.max(np.abs(tjvel-jvel))),
                                          float(np.max(np.abs(tpressure-pressure))))
                    bond_error=abs(float(np.linalg.norm(q[0]-q[1]))-LENGTH)
                    radial_error=abs(float(np.dot(q[0]-q[1],v[0]-v[1])))
                    identity = np.array_equal(scale,np.ones(3))
                    if identity and (float(np.max(np.abs(jpos)))>1e-9 or float(np.max(np.abs(jvel)))>1e-9):
                        raise ValueError('identity scale generated an impulse')
                    checks={'position_reference':position_error<1e-9,'velocity_reference':velocity_error<1e-8,
                            'impulse_reference':impulse_error<1e-7,'ledger_reference':pressure_error<1e-5,
                            'net_impulse':net_impulse<1e-9,'translation':translation_error<1e-7,
                            'axis_permutation':max(permutation_errors)<1e-7,
                            'bond':bond_error<1e-10,'radial_velocity':radial_error<1e-10}
                    report['cases'].append({'masses_dalton':masses,'direction':direction,'scale':scale.tolist(),
                        'checks':checks,'position_error_nm':position_error,'velocity_error_nm_ps':velocity_error,
                        'impulse_error_dalton_nm_ps':impulse_error,'pressure_ledger_error_bar':pressure_error,
                        'net_impulse_dalton_nm_ps':net_impulse,'translation_error_mixed_units':translation_error,
                        'axis_error_mixed_units':max(permutation_errors),'bond_error_nm':bond_error,
                        'radial_velocity_nm2_ps':radial_error,'pressure_ledger_bar':pressure.tolist()})
        if len(report['cases'])!=12 or any(sha(Path(path))!=pin for path,pin in pins.items()):
            raise ValueError('inputs changed or cases are missing')
        report['status']='passed' if all(all(c['checks'].values()) for c in report['cases']) else 'failed'
    except Exception as error:
        report['status']='failed'
        report['failure']={'type':type(error).__name__,'message':str(error)}
    with args.output.open('x') as file:
        json.dump(report,file,indent=2,allow_nan=False)
        file.write('\n')
    print(json.dumps({'status':report['status'],'failure':report['failure'],'cases':len(report['cases']),
          'failed_checks':[(i,[k for k,v in c['checks'].items() if not v]) for i,c in enumerate(report['cases']) if not all(c['checks'].values())]},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
