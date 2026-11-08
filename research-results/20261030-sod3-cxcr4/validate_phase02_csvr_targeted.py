#!/usr/bin/env python3
"""Targeted unpaired multiseed CSVR and variable-cell reference comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import threading
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_sync_csvr as original
import generate_phase02_dimer_pressure_long as long_fixture

ROOT=bonded.ROOT
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL=GATE/'CSVR_MULTISEED_TARGETED_PROTOCOL.md'
GRO_OLD=original.GRO
GRO_SLANTED=GATE/'dimer-pressure-long-slanted.gro'
DATASETS={'original':{'gro':GRO_OLD,'count':512,'gumol_start':10001,'gmx_start':20001},
          'slanted':{'gro':GRO_SLANTED,'count':128,'gumol_start':30001,'gmx_start':40001}}
STEPS=(0,50,100)
TARGETS=(('C1_x',0,0),('C2_y',2,1),('H2_y',3,1))
LIMITS={'box_nm':5e-5,'positions_nm':.002,'velocities_nm_ps':.02,'forces_kj_mol_nm':.05,'kinetic_kj_mol':1.5,'pressure_bar':.75}


def ensemble_arrays(samples,initial):
    if len(samples)<2:raise ValueError('insufficient ensemble samples')
    output={}
    for key in LIMITS:
        a=np.asarray([x[key] for x in samples],dtype=float)
        if not np.isfinite(a).all():raise ValueError('nonfinite ensemble '+key)
        if key=='positions_nm':
            boxes=np.asarray([x['box_nm'] for x in samples],dtype=float)[:,:,None,:]
            delta=a-initial[None,None,:,:];delta-=boxes*np.rint(delta/boxes)
            if np.any(np.abs(delta)>=.25*boxes):raise ValueError('ambiguous position image')
            a=initial[None,None,:,:]+delta
        output[key]=a
    return output


def point_comparison(gumol,reference,initial):
    a,b=ensemble_arrays(gumol,initial),ensemble_arrays(reference,initial)
    checks=[]
    for key,limit in LIMITS.items():
        x,y=a[key],b[key];means=(x.mean(axis=0),y.mean(axis=0));ses=(x.std(axis=0,ddof=1)/math.sqrt(len(x)),y.std(axis=0,ddof=1)/math.sqrt(len(y)))
        for index in np.ndindex(means[0].shape):
            m1,m2=float(means[0][index]),float(means[1][index]);error=abs(m1-m2)
            checks.append({'quantity':key,'index':list(index),'step':STEPS[index[0]],'gumol_mean':m1,'gromacs_mean':m2,'gumol_seed_se':float(ses[0][index]),'gromacs_seed_se':float(ses[1][index]),'error':error,'limit':limit,'passed':error<=limit})
    return {'status':'passed' if all(c['passed'] for c in checks) else 'failed','checks':checks,
            'max_error':{key:max(c['error'] for c in checks if c['quantity']==key) for key in LIMITS}}


def targeted_intervals(gumol,reference):
    if len(gumol)!=512 or len(reference)!=512:raise ValueError('expected 512 samples from each engine')
    x=np.asarray([s['velocities_nm_ps'] for s in gumol],dtype=float);y=np.asarray([s['velocities_nm_ps'] for s in reference],dtype=float)
    if x.shape!=(512,3,4,3) or y.shape!=(512,3,4,3) or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('invalid velocity ensembles')
    endpoints=[]
    for label,atom,axis in TARGETS:
        a,b=x[:,2,atom,axis],y[:,2,atom,axis];u=float(np.var(a,ddof=1)/512);v=float(np.var(b,ddof=1)/512);variance=u+v
        if not math.isfinite(variance) or variance<=0:raise ValueError('degenerate targeted variance')
        df=variance*variance/((u*u+v*v)/511);difference=float(a.mean()-b.mean());se=math.sqrt(variance);lower=difference-2.15*se;upper=difference+2.15*se
        if df<511-1e-8:raise ValueError('unexpected Welch degrees of freedom')
        endpoints.append({'label':label,'step':100,'gumol_mean_nm_ps':float(a.mean()),'gromacs_mean_nm_ps':float(b.mean()),'difference_nm_ps':difference,'standard_error_nm_ps':se,'welch_df':df,'interval_nm_ps':[lower,upper],'margin_nm_ps':[-.02,.02],'passed':lower>-.02 and upper<.02})
    return {'status':'passed' if all(e['passed'] for e in endpoints) else 'inconclusive','multiplier':2.15,'endpoints':endpoints}


def build_mdp(seed):
    return original.mdp(2.,seed)


def validate_ref(base,name,dt,fixture):
    refs={kind:np.asarray(phase.rows(base/(name+'-'+kind+'.xvg'),3,cols)) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
    text=(base/(name+'-pressure.xvg')).read_text();names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
    legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
    if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:raise ValueError('reference pressure labels/units differ')
    pressure=np.asarray(phase.rows(base/(name+'-pressure.xvg'),3,10));text=(base/(name+'-kinetic.xvg')).read_text()
    if '@ s0 legend "Kinetic En."' not in text or '@    yaxis  label "(kJ/mol)"' not in text:raise ValueError('reference kinetic energy label/units differ')
    kinetic=np.asarray(phase.rows(base/(name+'-kinetic.xvg'),3,2))
    for value in [*refs.values(),pressure,kinetic]:
        if np.max(np.abs(value[:,0]-np.asarray(STEPS)*dt/1000))>1e-8:raise ValueError('reference time schedule differs')
    box=refs['box']
    if np.any(box[:,1:4]<=0) or np.max(np.abs(box[:,4:]))>1e-12 or np.max(np.abs(refs['force'][:,1:]))<1e-5 or np.max(np.abs(box[-1,1:4]-box[0,1:4]))<1e-5:
        raise ValueError('invalid or insensitive reference cell/force')
    lines=fixture.read_text().splitlines();expected_box=np.asarray([float(x) for x in lines[6].split()]);expected_pos=np.asarray([[float(v) for v in line[20:].split()[:3]] for line in lines[2:6]])
    displacement=refs['position'][0,1:].reshape(4,3)-expected_pos;displacement-=box[0,1:4]*np.rint(displacement/box[0,1:4])
    if expected_box.shape!=(3,) or expected_pos.shape!=(4,3) or np.max(np.abs(box[0,1:4]-expected_box))>1e-12 or np.max(np.abs(displacement))>1e-9:raise ValueError('reference initial fixture mismatch')
    return {'positions_nm':refs['position'][:,1:].reshape(3,4,3),'velocities_nm_ps':refs['velocity'][:,1:].reshape(3,4,3),
            'forces_kj_mol_nm':refs['force'][:,1:].reshape(3,4,3),'box_nm':box[:,1:4],
            'pressure_bar':pressure[:,1:].reshape(3,3,3),'kinetic_kj_mol':kinetic[:,1]}


def run_sample(index,config,base,gumol,gmx,env):
    gs=config['gumol_start']+index;rs=config['gmx_start']+index;fixture=config['gro'];d=base/f'{index:04d}';d.mkdir(parents=True,exist_ok=False)
    name='reference';commands=[]
    def run(cmd,data=None):
        cmd=[str(x) for x in cmd];commands.append(cmd)
        p=subprocess.run(cmd,cwd=d,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
        (d/f'command-{len(commands):02d}.log').write_text(p.stdout+'\n'+p.stderr)
        if p.returncode:raise RuntimeError(f'failed {cmd}: {p.stderr[-2500:]}')
        return p
    g=original.validate_sample(json.loads(run([gumol,fixture,'2.0',str(gs)]).stdout),2.,gs)
    for m in g['applied_scale']:
        if np.any(np.diag(m)<=0) or np.max(np.abs(m-np.diag(np.diag(m))))>1e-12:raise ValueError('invalid Gumol scale')
    (d/(name+'.mdp')).write_text(build_mdp(rs))
    pre=run([gmx,'grompp','-f',name+'.mdp','-c',fixture,'-p',original.TOP,'-o',name+'.tpr','-po',name+'-processed.mdp','-maxwarn','2'])
    if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=2 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or 'You are not using center of mass motion removal' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00',pre.stderr):raise ValueError('unexpected warnings or reference degrees of freedom')
    proc=(d/(name+'-processed.mdp')).read_text()
    settings=[('integrator','md-vv'),('dt','0.002'),('nsteps','100'),('comm-mode','none'),('tcoupl','v-rescale'),('tc-grps','System'),('nsttcouple','1'),('tau-t','0.5'),('ref-t','300'),('ld-seed',str(rs)),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),('ref-p','110 90'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','50'),('nstvout','50'),('nstfout','50'),('nstenergy','50'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes')]
    for key,value in settings:
        if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',proc))!=1:raise ValueError('processed setting differs: '+key)
    run([gmx,'mdrun','-s',name+'.tpr','-deffnm',name,'-nt','1','-nb','cpu'])
    log=(d/(name+'.log')).read_text()
    if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log) or re.search(r'(?i)lincs (?:warning|failure)',log):raise ValueError('reference integration or constraints differ')
    run([gmx,'traj','-s',name+'.tpr','-f',name+'.trr','-ox',name+'-position.xvg','-ov',name+'-velocity.xvg','-of',name+'-force.xvg','-ob',name+'-box.xvg','-xvg','none','-fp'],'0\n')
    names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
    run([gmx,'energy','-f',name+'.edr','-o',name+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
    run([gmx,'energy','-f',name+'.edr','-o',name+'-kinetic.xvg','-xvg','xmgrace','-dp'],'Kinetic-En.\n0\n')
    ref=validate_ref(d,name,2.,fixture)
    return index,g,ref


def main():
    p=argparse.ArgumentParser()
    for name in ('gumol','gmx','work-dir','output'):p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT);actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256'];library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:raise ValueError('unpinned reference engine')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True);resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():raise ValueError('unexpected reference library')
    if GRO_SLANTED.read_text()!=long_fixture.generate('slanted'):raise ValueError('slanted fixture differs from generator')
    files=[Path(__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),Path(original.__file__).resolve(),Path(long_fixture.__file__).resolve(),PROTOCOL,GRO_OLD,GRO_SLANTED,original.TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_csvr_targeted_ensemble.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock']
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml');files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files};executables={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    base=args.work_dir.resolve();base.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'running','failure':None,'input_sha256':pins,'executables_sha256':executables,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(base),'datasets':{},'limitations':'Targeted post-failure investigation; seed independence and normal approximations are assumptions; not full dynamics or production validation.'}
    report_lock=threading.Lock()
    def save():
        temp=args.output.with_name(args.output.name+'.tmp');temp.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');os.replace(temp,args.output)
    save()
    try:
        for name,config in DATASETS.items():
            directory=base/name;directory.mkdir();n=config['count'];sample_g=[None]*n;sample_r=[None]*n
            info={'planned':n,'completed':0,'gumol_seed_range':[config['gumol_start'],config['gumol_start']+n-1],'gromacs_seed_range':[config['gmx_start'],config['gmx_start']+n-1],'errors':[]};report['datasets'][name]=info;save()
            # Exercise one declared sample first; this is included in the final ensemble.
            index,g,r=run_sample(0,config,directory,gumol,gmx,env);sample_g[index]=g;sample_r[index]=r;info['completed']=1;save()
            with ThreadPoolExecutor(max_workers=4) as pool:
                futures={pool.submit(run_sample,i,config,directory,gumol,gmx,env):i for i in range(1,n)}
                for future in as_completed(futures):
                    i=futures[future]
                    try:
                        index,g,r=future.result();sample_g[index]=g;sample_r[index]=r;info['completed']+=1
                    except Exception as e:
                        info['errors'].append({'index':i,'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()})
                    if info['completed']%32==0 or info['errors']:
                        with report_lock:save()
                    if info['completed']%64==0:print(name,info['completed'],'of',n,flush=True)
            if info['errors'] or info['completed']!=n:
                raise RuntimeError(f'{name} contains failed or missing runs')
            initial=np.asarray([[float(v) for v in line[20:].split()[:3]] for line in config['gro'].read_text().splitlines()[2:6]])
            info['point_comparison']=point_comparison(sample_g,sample_r,initial)
            if name=='original':
                info['targeted_intervals']=targeted_intervals(sample_g,sample_r)
                info['descriptive_blocks']=[]
                for block in range(8):
                    summary=point_comparison(sample_g[block*64:(block+1)*64],sample_r[block*64:(block+1)*64],initial)
                    failed=[c for c in summary['checks'] if not c['passed']]
                    info['descriptive_blocks'].append({'block':block+1,'status':summary['status'],'failed_checks':len(failed),'max_error':summary['max_error'],'target_velocity_checks':[c for c in summary['checks'] if c['quantity']=='velocities_nm_ps' and c['step']==100 and tuple(c['index'][1:]) in ((0,0),(2,1),(3,1))]})
            save()
        if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or any(bonded.sha(Path(k))!=v for k,v in executables.items()):raise ValueError('inputs changed during comparison')
        report['artifact_sha256']={str(f.relative_to(base)):bonded.sha(f) for f in sorted(base.rglob('*')) if f.is_file()}
        report['status']='completed'
    except Exception as e:
        report['status']='incomplete';report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    save();print('status',report['status'],flush=True)
    if report['status']!='completed':raise SystemExit(1)


if __name__=='__main__':main()
