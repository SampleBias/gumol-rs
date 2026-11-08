#!/usr/bin/env python3
"""Reconstruct dimer impulse pressure independently from long GROMACS states."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import traceback

import numpy as np
import generate_phase02_dimer_pressure_long as generator
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_legacy_start_scale as prior
import validate_phase02_sync_multi_crossing as multi

ROOT=bonded.ROOT
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL=GATE/'DIMER_PRESSURE_LONG_PROTOCOL.md'
FIXTURES={name:GATE/f'dimer-pressure-long-{name}.gro' for name in generator.CASES}
STEPS=np.arange(0,1001,10)
MASS=np.array([12.,1.,12.,1.])
BAR=1e25/6.02214076e23


def image(delta,box):
    frac=np.asarray(delta,dtype=float)/box
    if not np.isfinite(frac).all() or np.any(np.abs(np.abs(frac-np.rint(frac))-.5)<1e-10):
        raise ValueError('ambiguous minimum image')
    return np.asarray(delta,dtype=float)-box*np.rint(frac)


def reconstruct(position,velocity,box,dt):
    x=np.asarray(position,dtype=float);v=np.asarray(velocity,dtype=float);box=np.asarray(box,dtype=float)
    if x.shape!=(4,3) or v.shape!=(4,3) or box.shape!=(3,) or not all(np.isfinite(a).all() for a in (x,v,box)) or np.any(box<=0) or not math.isfinite(dt) or dt<=0:
        raise ValueError('invalid reconstruction state')
    r=image(x[0]-x[2],box);r2=float(r@r)
    if r2<=0 or abs(math.sqrt(r2)-.8)<1e-8:
        raise ValueError('invalid or cutoff-ambiguous pair')
    force=np.zeros((4,3))
    if r2<.8**2:
        ratio=(.3**2/r2)**3
        force[0]=24*.4*(2*ratio**2-ratio)*r/r2
        force[2]=-force[0]
    physical=np.outer(r,force[0])
    trial=x+dt*(v+.5*dt*force/MASS[:,None])
    constraint=np.zeros((3,3));lambdas=[]
    for a,b in ((0,1),(2,3)):
        old=image(x[a]-x[b],box);rt=image(trial[a]-trial[b],box);inverse_mass=1/MASS[a]+1/MASS[b]
        lam=0.
        for _ in range(30):
            rr=rt+lam*inverse_mass*old;residual=float(rr@rr-.1**2)
            if abs(residual)<1e-15: break
            slope=2*inverse_mass*float(rr@old)
            if abs(slope)<1e-12: raise ValueError('singular bond projection')
            lam-=residual/slope
        else: raise ValueError('independent projection did not converge')
        constraint+=lam/(dt*dt)*np.outer(old,old);lambdas.append(lam)
    kinetic=np.einsum('i,ij,ik->jk',MASS,v,v)
    volume=float(np.prod(box));contribution=2*constraint/volume*BAR
    pressure=(kinetic+physical)/volume*BAR+contribution
    return {'force':force,'physical_virial':physical,'constraint_virial':constraint,'contribution':contribution,'pressure':pressure,'lambdas':lambdas}


def compare(gumol,ref,dt,name):
    if set(gumol)!={'schema_version','dt_fs','frames'} or gumol['schema_version']!=1 or gumol['dt_fs']!=dt or len(gumol['frames'])!=1001:
        raise ValueError('invalid Gumol identity')
    references={}
    for key,cols in [('position',13),('velocity',13),('force',13),('box',7),('pressure',10)]:
        a=np.asarray(ref[key],dtype=float)
        if a.shape!=(101,cols) or not np.isfinite(a).all() or np.max(np.abs(a[:,0]-STEPS*dt/1000))>1e-9:
            raise ValueError('invalid reference '+key)
        references[key]=a
    boxes=references['box'][:,1:4]
    if np.any(boxes<=0) or np.max(np.abs(references['box'][:,4:]))>1e-12 or np.max(np.abs(boxes[0]-generator.CASES[name]['box']))>1e-12:
        raise ValueError('invalid reference box')
    initial=np.asarray(generator.CASES[name]['positions']);delta=references['position'][0,1:].reshape(4,3)-initial
    delta=np.array([image(d,boxes[0]) for d in delta])
    if np.max(np.abs(delta))>1e-9: raise ValueError('reference fixture mismatch')
    fields=[('positions_nm',(4,3)),('velocities_nm_ps',(4,3)),('forces_kj_mol_nm',(4,3)),('box_nm',(3,)),('pressure_bar',(3,3)),('position_virial_kj_mol',(3,3)),('applied_scale',(3,3))]
    frames=[]
    for step,f in enumerate(gumol['frames']):
        if f['step']!=step or not math.isfinite(f['time_ps']) or abs(f['time_ps']-step*dt/1000)>1e-9: raise ValueError('invalid Gumol frame time')
        a={}
        for key,shape in fields:
            value=np.asarray(f[key],dtype=float)
            if value.shape!=shape or not np.isfinite(value).all(): raise ValueError('invalid Gumol '+key)
            a[key]=value
        if np.any(a['box_nm']<=0) or np.any(np.diag(a['applied_scale'])<=0) or np.max(np.abs(a['applied_scale']-np.diag(np.diag(a['applied_scale']))))>1e-12:
            raise ValueError('invalid Gumol box or scale')
        frames.append(a)
    for i in range(1000):
        if np.max(np.abs(np.diag(frames[i]['applied_scale'])-frames[i+1]['box_nm']/frames[i]['box_nm']))>1e-12:
            raise ValueError('recorded Gumol scale differs from cell')
    scale_change=float(max(np.max(np.abs(np.diag(f['applied_scale'])-1)) for f in frames[:1000]))
    reference_cell_change=float(np.max(np.abs(boxes[1:]/boxes[:-1]-1)))
    if scale_change<=1e-6 or reference_cell_change<=1e-6:
        raise ValueError('insensitive cell scaling')
    maxima={};failures={};counts={};first_failure={}; strongest=None;signal=0.;omitted=0.
    def add(key,delta,limit,step):
        values=np.abs(np.asarray(delta,dtype=float)).ravel()
        if not np.isfinite(values).all():raise ValueError('nonfinite comparison '+key)
        maxima[key]=max(maxima.get(key,0.),float(np.max(values)));indices=np.flatnonzero(values>limit)
        failures[key]=failures.get(key,0)+len(indices);counts[key]=counts.get(key,0)+len(values)
        if len(indices) and key not in first_failure:
            idx=int(indices[0]);first_failure[key]={'step':int(step),'index':idx,'error':float(values[idx]),'limit':limit}
    for row,step in enumerate(STEPS):
        f=frames[step];pos=references['position'][row,1:].reshape(4,3);vel=references['velocity'][row,1:].reshape(4,3);box=boxes[row]
        displacement=np.array([image(d,box) for d in f['positions_nm']-pos])
        add('positions_nm',displacement,1e-6,step)
        for key,refkey,limit in [('velocities_nm_ps','velocity',1e-4),('forces_kj_mol_nm','force',1e-5),('box_nm','box',1e-6),('pressure_bar','pressure',.005)]:
            values=f[key].ravel();add(key,values-references[refkey][row,1:1+len(values)],limit,step)
        pred=reconstruct(pos,vel,box,dt/1000)
        add('analytic_force_kj_mol_nm',pred['force'].ravel()-references['force'][row,1:],1e-5,step)
        add('independent_impulse_kj_mol',pred['constraint_virial']-f['position_virial_kj_mol'],.002,step)
        ref_pressure=references['pressure'][row,1:].reshape(3,3)
        add('independent_pressure_bar',pred['pressure']-ref_pressure,.005,step)
        omitted=max(omitted,float(np.max(np.abs(pred['pressure']-pred['contribution']-ref_pressure))))
        current=float(np.max(np.abs(pred['contribution'])))
        if current>signal:
            signal=current
            strongest={'step':int(step),'constraint_pressure_bar':pred['contribution'].tolist(),'independent_impulse_kj_mol':pred['constraint_virial'].tolist(),'gumol_impulse_kj_mol':f['position_virial_kj_mol'].tolist(),'independent_pressure_bar':pred['pressure'].tolist(),'reference_pressure_bar':ref_pressure.tolist()}
    if signal<=1e-4 or np.max(np.abs(frames[0]['forces_kj_mol_nm']))<=1e-5 or np.max(np.abs(frames[0]['velocities_nm_ps']))<=1e-5:
        raise ValueError('insensitive fixture')
    rp=references['position'][:,1:].reshape(101,4,3);rv=references['velocity'][:,1:].reshape(101,4,3)
    gp=np.asarray([frames[s]['positions_nm'] for s in STEPS]);gb=np.asarray([frames[s]['box_nm'] for s in STEPS]);gv=np.asarray([frames[s]['velocities_nm_ps'] for s in STEPS])
    for vel,cell in ((rv,boxes),(gv,gb)):
        if float(np.max(np.abs(vel*(10*dt/1000)/cell[:,None,:])))>=.1: raise ValueError('crossing cadence insufficient')
    crossings={}
    for label,atom,axis in [('C1_x',0,0),('C2_y',2,1)]:
        gs=multi.first_crossing(gp,gb,atom,axis,STEPS);rs=multi.first_crossing(rp,boxes,atom,axis,STEPS)
        if gs is None or rs is None:raise ValueError('required crossing not observed: '+label)
        crossings[label]={'gumol_first_sample_step':gs,'gromacs_first_sample_step':rs}
    return {'status':'passed' if all(v==0 for v in failures.values()) else 'failed','max_error':maxima,'failed_checks':failures,'check_counts':counts,'first_failure':first_failure,'constraint_signal_max_bar':signal,'omitted_impulse_max_pressure_error_bar':omitted,'gumol_max_step_scale_change':scale_change,'reference_max_sample_cell_change':reference_cell_change,'strongest_signal_sample':strongest,'crossings':crossings}


def main():
    p=argparse.ArgumentParser()
    for n in ('gumol','gmx','work-dir','output'):p.add_argument('--'+n,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256'];library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:raise ValueError('unpinned reference')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True);resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():raise ValueError('unexpected reference library')
    for name,path in FIXTURES.items():
        if path.read_text()!=generator.generate(name):raise ValueError('fixture differs from generator')
    files=[Path(__file__).resolve(),Path(generator.__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),Path(prior.__file__).resolve(),Path(multi.__file__).resolve(),PROTOCOL,multi.TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_dimer_pressure_long.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock',*FIXTURES.values()]
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml');files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files};binaries={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'executables_sha256':binaries,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(args.work_dir),'commands':[],'cases':[],'limitations':'Independent algebraic reconstruction from sampled GROMACS states, not an independent long-time simulation or production validation.'}
    try:
        base=args.work_dir;base.mkdir(parents=True,exist_ok=False)
        def run(command,data=None):
            command=[str(x) for x in command];report['commands'].append(command)
            r=subprocess.run(command,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
            (base/f"command-{len(report['commands']):03}.log").write_text(r.stdout+'\n'+r.stderr)
            if r.returncode:raise RuntimeError(f'command failed {command}: {r.stderr[-2500:]}')
            return r
        for name in generator.CASES:
            for dt in (1.,2.):
                tag=f'{name}-{int(dt)}fs';case={'fixture':name,'dt_fs':dt,'error':None};report['cases'].append(case)
                try:
                    g=json.loads(run([gumol,FIXTURES[name],str(dt)]).stdout)
                    mdp=prior.mdp(dt)
                    for old,new in [('nsteps = 10','nsteps = 1000'),('ref-p = 100 100','ref-p = 110 90'),('nstenergy = 1','nstenergy = 10'),('nstxout = 1','nstxout = 10'),('nstvout = 1','nstvout = 10'),('nstfout = 1','nstfout = 10')]:
                        if mdp.count(old)!=1:raise ValueError('unexpected base MD setting')
                        mdp=mdp.replace(old,new)
                    (base/(tag+'.mdp')).write_text(mdp)
                    pre=run([gmx,'grompp','-f',tag+'.mdp','-c',FIXTURES[name],'-p',multi.TOP,'-o',tag+'.tpr','-po',tag+'-processed.mdp','-maxwarn','2'])
                    if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=2 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or 'You are not using center of mass motion removal' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00',pre.stderr):raise ValueError('unexpected preprocessing warnings or degrees of freedom')
                    processed=(base/(tag+'-processed.mdp')).read_text()
                    settings=[('integrator','md-vv'),('dt',str(dt/1000.)),('nsteps','1000'),('comm-mode','none'),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),('ref-p','110 90'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','10'),('nstvout','10'),('nstfout','10'),('nstenergy','10'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes'),('tcoupl','no')]
                    for key,value in settings:
                        if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',processed))!=1:raise ValueError('processed setting differs: '+key)
                    run([gmx,'mdrun','-s',tag+'.tpr','-deffnm',tag,'-nt','1','-nb','cpu'])
                    log=(base/(tag+'.log')).read_text()
                    if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log) or re.search(r'(?i)lincs (?:warning|failure)',log):raise ValueError('reference constraint path differs')
                    run([gmx,'traj','-s',tag+'.tpr','-f',tag+'.trr','-ox',tag+'-position.xvg','-ov',tag+'-velocity.xvg','-of',tag+'-force.xvg','-ob',tag+'-box.xvg','-xvg','none','-fp'],'0\n')
                    ref={kind:phase.rows(base/(tag+'-'+kind+'.xvg'),101,cols) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
                    names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ'];run([gmx,'energy','-f',tag+'.edr','-o',tag+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
                    text=(base/(tag+'-pressure.xvg')).read_text();legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
                    if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:raise ValueError('pressure labels differ')
                    ref['pressure']=phase.rows(base/(tag+'-pressure.xvg'),101,10);case['comparison']=compare(g,ref,dt,name)
                except Exception as e:case['error']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
        if any(bonded.sha(ROOT/n)!=h for n,h in pins.items()) or any(bonded.sha(Path(n))!=h for n,h in binaries.items()):raise ValueError('input or executable changed during comparison')
        report['artifact_sha256']={f.name:bonded.sha(f) for f in sorted(base.iterdir()) if f.is_file()}
        report['status']='passed' if len(report['cases'])==4 and all(c['error'] is None and c['comparison']['status']=='passed' for c in report['cases']) else 'failed'
    except Exception as e:report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    for c in report['cases']:print(c['fixture'],c['dt_fs'],c['error'] or c['comparison']['status'])
    if report['status']!='passed':raise SystemExit(1)


if __name__=='__main__':main()
