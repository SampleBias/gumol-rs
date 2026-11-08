#!/usr/bin/env python3
"""High-precision independent KKT reference for recorded rigid-water steps."""
import argparse
from decimal import Decimal,localcontext
import hashlib
import json
from pathlib import Path

import numpy as np
from fullstep_pressure_reference import CONVERSION,TAU,TARGET,spec

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
D=Decimal


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dec(value):
    return D.from_float(float(value))


def arr(value):
    return [[dec(x) for x in row] for row in value]


def zeros(n,m):
    return [[D(0) for _ in range(m)] for _ in range(n)]


def solve(matrix,rhs):
    n=len(rhs);a=[list(row)+[rhs[i]] for i,row in enumerate(matrix)]
    for k in range(n):
        pivot=max(range(k,n),key=lambda i:abs(a[i][k]))
        if a[pivot][k]==0:
            raise ValueError('singular Decimal linear system')
        a[k],a[pivot]=a[pivot],a[k]
        for i in range(k+1,n):
            factor=a[i][k]/a[k][k]
            for j in range(k,n+1):
                a[i][j]-=factor*a[k][j]
    out=[D(0)]*n
    for i in range(n-1,-1,-1):
        out[i]=(a[i][n]-sum(a[i][j]*out[j] for j in range(i+1,n)))/a[i][i]
    return out


def jacobian(q,bonds):
    rows=zeros(len(bonds),9)
    for k,(i,j,_) in enumerate(bonds):
        for c in range(3):
            delta=q[i][c]-q[j][c]
            rows[k][3*i+c]=delta;rows[k][3*j+c]=-delta
    return rows


def velocity_project(q,trial,masses,bonds):
    j=jacobian(q,bonds);flat=[x for row in trial for x in row];inv=[D(1)/m for m in masses for _ in range(3)]
    gram=[[sum(j[a][k]*inv[k]*j[b][k] for k in range(9)) for b in range(3)] for a in range(3)]
    rhs=[sum(j[a][k]*flat[k] for k in range(9)) for a in range(3)]
    multiplier=solve(gram,rhs)
    out=[flat[k]-inv[k]*sum(j[a][k]*multiplier[a] for a in range(3)) for k in range(9)]
    return [out[i*3:i*3+3] for i in range(3)]


def position_project(trial,masses,bonds):
    flat=[x for row in trial for x in row];q=list(flat);lam=[D(0)]*3;residual=D('Infinity')
    for iteration in range(30):
        qmat=[q[i*3:i*3+3] for i in range(3)]
        j=jacobian(qmat,bonds)
        residuals=[masses[k//3]*(q[k]-flat[k])+sum(j[a][k]*lam[a] for a in range(3)) for k in range(9)]
        residuals += [sum((qmat[i][c]-qmat[jj][c])**2 for c in range(3))/2-length*length/2 for i,jj,length in bonds]
        residual=max(abs(x) for x in residuals)
        if residual<D('1e-55'):
            return qmat,residual,iteration
        matrix=zeros(12,12)
        for k in range(9):
            matrix[k][k]=masses[k//3]
        for a,(i,jj,_) in enumerate(bonds):
            for c in range(3):
                x,y=3*i+c,3*jj+c
                matrix[x][x]+=lam[a];matrix[y][y]+=lam[a]
                matrix[x][y]-=lam[a];matrix[y][x]-=lam[a]
            for k in range(9):
                matrix[k][9+a]=j[a][k];matrix[9+a][k]=j[a][k]
        update=solve(matrix,[-x for x in residuals])
        q=[q[k]+update[k] for k in range(9)]
        lam=[lam[a]+update[9+a] for a in range(3)]
    raise ValueError(f'Decimal position KKT did not converge: {residual}')


def symmoment(q,impulse,masses,h):
    total=sum(masses);center=[sum(masses[i]*q[i][c] for i in range(3))/total for c in range(3)]
    out=zeros(3,3)
    for a in range(3):
        for b in range(3):
            out[a][b]=sum(((q[i][a]-center[a])*impulse[i][b]+(q[i][b]-center[b])*impulse[i][a])/2 for i in range(3))/h
    return out


def step(state,masses,bonds,force,h,kappa):
    q,v,box,previous=(state[k] for k in ('q','v','box','pressure'))
    vtrial=[[v[i][c]+h*force[i][c]/(2*masses[i]) for c in range(3)] for i in range(3)]
    va=velocity_project(q,vtrial,masses,bonds)
    ja=[[masses[i]*(va[i][c]-vtrial[i][c]) for c in range(3)] for i in range(3)]
    qd=[[q[i][c]+h*va[i][c] for c in range(3)] for i in range(3)]
    qp,resd,itd=position_project(qd,masses,bonds)
    jd=[[masses[i]*(qp[i][c]-qd[i][c])/h for c in range(3)] for i in range(3)]
    vh=[[va[i][c]+(qp[i][c]-qd[i][c])/h for c in range(3)] for i in range(3)]
    if previous is None:
        scale=[D(1)]*3
    else:
        lat=(previous[0][0]+previous[1][1])/2
        ps=[lat,lat,previous[2][2]]
        scale=[D(1)-kappa*h/(3*dec(TAU))*(dec(TARGET[c])-ps[c]) for c in range(3)]
    newbox=[box[c]*scale[c] for c in range(3)]
    affine=[[qp[i][c]*scale[c] for c in range(3)] for i in range(3)]
    qplus,ress,its=position_project(affine,masses,bonds)
    js=[[masses[i]*(qplus[i][c]-affine[i][c])/h for c in range(3)] for i in range(3)]
    vh=[[vh[i][c]+(qplus[i][c]-affine[i][c])/h for c in range(3)] for i in range(3)]
    vb=[[vh[i][c]+h*force[i][c]/(2*masses[i]) for c in range(3)] for i in range(3)]
    vplus=velocity_project(qplus,vb,masses,bonds)
    jb=[[masses[i]*(vplus[i][c]-vb[i][c]) for c in range(3)] for i in range(3)]
    impulses={'A':ja,'D':jd,'S':js,'B':jb};anchors={'A':q,'D':qp,'S':qplus,'B':qplus}
    moments={key:symmoment(anchors[key],impulses[key],masses,h) for key in impulses}
    kinetic=[[sum(masses[i]*vplus[i][a]*vplus[i][b] for i in range(3)) for b in range(3)] for a in range(3)]
    total=sum(masses);center=[sum(masses[i]*qplus[i][c] for i in range(3))/total for c in range(3)]
    physical=[[sum(((qplus[i][a]-center[a])*force[i][b]+(qplus[i][b]-center[b])*force[i][a])/2 for i in range(3)) for b in range(3)] for a in range(3)]
    volume=newbox[0]*newbox[1]*newbox[2]
    pressure=[[(kinetic[a][b]+physical[a][b]+sum(moments[key][a][b] for key in impulses))/volume*dec(CONVERSION) for b in range(3)] for a in range(3)]
    geometry=max(abs(sum((qplus[i][c]-qplus[j][c])**2 for c in range(3)).sqrt()-length) for i,j,length in bonds)
    radial=max(abs(sum((qplus[i][c]-qplus[j][c])*(vplus[i][c]-vplus[j][c]) for c in range(3))) for i,j,_ in bonds)
    net=max(abs(sum(impulses[key][i][c] for i in range(3))) for key in impulses for c in range(3))
    momentum=max(abs(sum(impulses[key][i][c] for key in impulses)-(masses[i]*(vplus[i][c]-v[i][c])-h*force[i][c])) for i in range(3) for c in range(3))
    return {'q':qplus,'v':vplus,'box':newbox,'pressure':pressure,'scale':scale,
            'impulses':impulses,'moments':moments,'kinetic':kinetic,'physical':physical,
            'q_drift':qd,'q_projected':qp,'q_affine':affine,'v_after_first_projection':va,
            'geometry_residual':geometry,'radial_residual':radial,'net_impulse_residual':net,'momentum_residual':momentum,
            'newton_residual':max(resd,ress),'newton_iterations':[itd,its]}


def flatten(value):
    if isinstance(value,dict):
        return [x for key in sorted(value) for x in flatten(value[key])]
    if isinstance(value,(list,tuple)):
        return [x for item in value for x in flatten(item)]
    return [value]


def difference_decimal(left,right):
    a,b=flatten(left),flatten(right)
    if len(a)!=len(b):
        raise ValueError('different array sizes')
    return max((abs(x-y) for x,y in zip(a,b)),default=D(0))


def difference_record(left,right):
    a=flatten(left);b=[dec(x) for x in flatten(right)]
    if len(a)!=len(b):
        raise ValueError('different recorded array sizes')
    return max((abs(x-y) for x,y in zip(a,b)),default=D(0))


def simulate(case,branch,precision):
    with localcontext() as ctx:
        ctx.prec=precision
        masses0,bonds0,_,force0,rawv0=spec('water')
        masses=[dec(x) for x in masses0];force=arr(force0);rawv=arr(rawv0)
        rounded=branch=='openmm'
        bonds=[(i,j,dec(float(np.float32(length)) if rounded else length)) for i,j,length in bonds0]
        h=dec(case['timestep_fs']/1000);kappa=dec(case['compressibility_per_bar'])
        first=case['steps'][0][branch];qd=arr(first['q_drift']);va=arr(first['v_after_first_projection'])
        q0=[[qd[i][c]-h*va[i][c] for c in range(3)] for i in range(3)]
        v0=velocity_project(q0,rawv,masses,bonds)
        state={'q':q0,'v':v0,'box':[dec(x) for x in first['box']],'pressure':None}
        states=[]
        for _ in range(2):
            state=step(state,masses,bonds,force,h,kappa);states.append(state)
        return states


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('output exists')
    original=json.loads(args.reference.read_text())
    source=ROOT/'research-results/20261030-sod3-cxcr4/fullstep_pressure_reference.py'
    if original['failure'] is not None or len(original['cases'])!=16 or original['input_sha256'].get(str(source.resolve()))!=sha(source):
        raise ValueError('full-step reference or source differs')
    paths=[args.reference,source,Path(__file__).resolve(),GATE/'RECIPROCAL_RULE_WATER_PRECISION_PROTOCOL.md']
    pins={str(p):sha(p) for p in paths}
    output={'schema_version':1,'kind':'decimal-precision-aware-water-reference','status':'incomplete','failure':None,
            'input_sha256':pins,'cases':[],
            'limitations':'Independent KKT arithmetic checks the specified discrete convention. Rounded-target comparisons deliberately use different target values and do not change the prior failure or validate pressure physics.'}
    try:
        for case in original['cases']:
            if case['molecule']!='water':
                continue
            for branch in ('mass_metric','openmm'):
                p70,p90=simulate(case,branch,70),simulate(case,branch,90)
                item={'cell':case['cell'],'timestep_fs':case['timestep_fs'],
                      'compressibility_per_bar':case['compressibility_per_bar'],'branch':branch,
                      'target_policy':'original-binary64' if branch=='mass_metric' else 'observed-binary32-rounded',
                      'steps':[]}
                output['cases'].append(item)
                for index in range(2):
                    a,b=p70[index],p90[index];saved=case['steps'][index][branch]
                    keys=('q','v','box','scale','impulses','moments','kinetic','physical','pressure','q_drift','q_projected','q_affine','v_after_first_projection')
                    convergence=max(difference_decimal(a[k],b[k]) for k in keys)
                    position=max(difference_record(a[k],saved[k]) for k in ('q','q_drift','q_projected','q_affine'))
                    velocity=max(difference_record(a[k],saved[k]) for k in ('v','v_after_first_projection'))
                    impulse=difference_record(a['impulses'],saved['impulses'])
                    moment=difference_record(a['moments'],saved['moments'])
                    pressure=difference_record(a['pressure'],saved['pressure'])
                    residual=max(a['newton_residual'],b['newton_residual'])
                    identity=max(a[k] for k in ('geometry_residual','radial_residual','net_impulse_residual','momentum_residual'))
                    checks={'position':position<D('1e-11'),'velocity':velocity<D('1e-8'),
                            'impulse':impulse<D('1e-7'),'moment':moment<D('1e-5'),
                            'pressure':pressure<D('1e-5'),'precision_convergence':convergence<D('1e-25'),
                            'newton_residual':residual<D('1e-50'),'constraint_and_momentum_identities':identity<D('1e-50')}
                    item['steps'].append({'step':index+1,'max_position_nm':float(position),'max_velocity_nm_ps':float(velocity),
                        'max_impulse_dalton_nm_ps':float(impulse),'max_moment_kj_mol':float(moment),
                        'max_pressure_bar':float(pressure),'precision_70_90_max':str(convergence),
                        'newton_residual_max':str(residual),'identity_residual_max':str(identity),
                        'newton_iterations_70':a['newton_iterations'],'checks':checks})
        if len(output['cases'])!=16 or any(sha(Path(p))!=digest for p,digest in pins.items()):
            raise ValueError('missing cases or changed input')
        output['status']='passed' if all(all(step['checks'].values()) for case in output['cases'] for step in case['steps']) else 'failed'
    except Exception as error:
        output['status']='failed';output['failure']={'type':type(error).__name__,'message':str(error)}
    with args.output.open('x') as f:
        json.dump(output,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':output['status'],'failure':output['failure'],'cases':len(output['cases']),
        'failed_checks':[(c['cell'],c['timestep_fs'],c['compressibility_per_bar'],c['branch'],s['step'],
                          [k for k,v in s['checks'].items() if not v])
                         for c in output['cases'] for s in c['steps'] if not all(s['checks'].values())]},indent=2))
    if output['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
