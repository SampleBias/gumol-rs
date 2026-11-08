#!/usr/bin/env python3
"""Compare fixed-state CSVR seed batches with noncentral chi-square theory."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import traceback

import numpy as np
import generate_phase02_csvr_seed_batches as generator
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_sync_csvr as original

ROOT=bonded.ROOT
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL=GATE/'CSVR_SEED_BATCH_ANALYTICAL_PROTOCOL.md'
FIXTURE=GATE/'csvr-seed-batches-fixture.gro'
LABELS=GATE/'csvr-seed-batches-labels.json'
TOP=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine/csvr-multiseed.top'
STEPS=(0,1,100)
GROMACS_KBT=1.380649e-23*6.02214076e23*300/1000
EXPECTED_K=.5*13*(.18**2+.01**2+.18**2)


def noncentral_cdf(value,nu,noncentrality,scale):
    if not all(math.isfinite(x) for x in (value,noncentrality,scale)) or nu!=10 or noncentrality<0 or scale<=0:
        raise ValueError('invalid noncentral chi-square parameters')
    if value<=0:return 0.
    x=value/(2*scale);mu=noncentrality/2
    if x>700 or mu>700:raise ValueError('unsupported numerical range')
    weight=math.exp(-mu);total=0.;weight_sum=0.
    for k in range(1000):
        term=math.exp(-x);tail=term
        for j in range(1,nu//2+k):
            term*=x/j;tail+=term
        central=max(0.,min(1.,1-tail));total+=weight*central;weight_sum+=weight
        if k>mu+12*math.sqrt(mu+1)+12 and weight<1e-18:break
        weight*=mu/(k+1)
    else:raise ValueError('Poisson mixture did not converge')
    if abs(weight_sum-1)>1e-12 or not math.isfinite(total):raise ValueError('incomplete Poisson mixture')
    return max(0.,min(1.,total))


def theory(e0,steps):
    if not math.isfinite(e0) or e0<=0 or steps not in (1,100):raise ValueError('invalid initial energy or time')
    c=math.exp(-steps/250.);a=(1-c)/2.;lam=2*c*e0/(1-c);nu=10.
    mean=a*(nu+lam);variance=2*a*a*(nu+2*lam);kappa4=48*a**4*(nu+4*lam)
    points=[mean-math.sqrt(variance),mean,mean+math.sqrt(variance)]
    return {'mean':mean,'variance':variance,'fourth_cumulant':kappa4,'points':points,'cdf':[noncentral_cdf(x,10,lam,a) for x in points],'noncentrality':lam,'scale':a}


def assess(values,e0,steps):
    x=np.asarray(values,dtype=float)
    if x.ndim!=1 or len(x)<512 or not np.isfinite(x).all() or np.any(x<0):raise ValueError('invalid sample batch')
    n=len(x);t=theory(e0,steps);mean=float(np.mean(x));var=float(np.var(x,ddof=1))
    if var<=0:raise ValueError('degenerate batch')
    mean_se=math.sqrt(t['variance']/n);var_se=math.sqrt((t['fourth_cumulant']+2*n/(n-1)*t['variance']**2)/n)
    checks=[{'metric':'mean','observed':mean,'expected':t['mean'],'se':mean_se,'z':(mean-t['mean'])/mean_se},
            {'metric':'variance','observed':var,'expected':t['variance'],'se':var_se,'z':(var-t['variance'])/var_se}]
    for i,(point,p) in enumerate(zip(t['points'],t['cdf'])):
        if not 0<p<1:raise ValueError('degenerate theoretical CDF')
        observed=float(np.mean(x<=point));se=math.sqrt(p*(1-p)/n)
        checks.append({'metric':f'cdf_{i}','point':point,'observed':observed,'expected':p,'se':se,'z':(observed-p)/se})
    for check in checks:check['passed']=abs(check['z'])<=6.
    return {'status':'passed' if all(c['passed'] for c in checks) else 'failed','n':n,'steps':steps,'theory':t,'checks':checks}


def mdp(seed=None):
    text=phase.mdp(2.,'off')
    repl=[('nsteps = 1','nsteps = 100'),('rvdw = 1.0','rvdw = 0.8'),('rcoulomb = 1.0','rcoulomb = 0.8'),
          ('nstlog = 1','nstlog = 100'),('nstxout = 1','nstxout = 0'),('nstvout = 1','nstvout = 0'),('nstfout = 1','nstfout = 0')]
    if seed is not None:repl.append(('tcoupl = no',f'tcoupl = v-rescale\ntc-grps = System\ntau-t = 0.5\nref-t = 300\nnsttcouple = 1\nld-seed = {seed}'))
    for before,after in repl:
        if text.count(before)!=1:raise ValueError('base reference settings differ')
        text=text.replace(before,after)
    return text


def run_gromacs(seed,base,gmx,env):
    base.mkdir(parents=True,exist_ok=False);commands=[]
    def run(cmd,data=None):
        cmd=[str(x) for x in cmd];commands.append(cmd)
        p=subprocess.run(cmd,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
        (base/f'command-{len(commands):02d}.log').write_text(p.stdout+'\n'+p.stderr)
        if p.returncode:raise RuntimeError(f'failed {cmd}: {p.stderr[-2500:]}')
        return p
    (base/'input.mdp').write_text(mdp(seed))
    pre=run([gmx,'grompp','-f','input.mdp','-c',FIXTURE,'-p',TOP,'-o','run.tpr','-po','processed.mdp','-maxwarn','1'])
    if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=1 or 'You are not using center of mass motion removal' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00',pre.stderr):raise ValueError('unexpected reference warnings or degrees of freedom')
    proc=(base/'processed.mdp').read_text()
    settings=[('integrator','md-vv'),('dt','0.002'),('nsteps','100'),('comm-mode','none'),('pcoupl','no'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','0'),('nstvout','0'),('nstfout','0'),('nstenergy','1'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes'),('tcoupl','no' if seed is None else 'v-rescale')]
    if seed is not None:settings += [('tc-grps','System'),('nsttcouple','1'),('tau-t','0.5'),('ref-t','300'),('ld-seed',str(seed))]
    for key,value in settings:
        if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',proc))!=1:raise ValueError('processed setting differs: '+key)
    run([gmx,'mdrun','-s','run.tpr','-deffnm','run','-nt','1','-nb','cpu'])
    log=(base/'run.log').read_text()
    if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log) or re.search(r'(?i)lincs (?:warning|failure)',log):raise ValueError('reference integration/constraint path differs')
    run([gmx,'energy','-f','run.edr','-o','kinetic.xvg','-xvg','xmgrace','-dp'],'Kinetic-En.\n0\n')
    text=(base/'kinetic.xvg').read_text()
    if '@ s0 legend "Kinetic En."' not in text or '@    yaxis  label "(kJ/mol)"' not in text:raise ValueError('reference kinetic energy labels differ')
    vals=np.asarray(phase.rows(base/'kinetic.xvg',101,2))
    if np.max(np.abs(vals[:,0]-np.arange(101)*.002))>1e-8 or np.any(vals[:,1]<0) or abs(vals[0,1]-EXPECTED_K)>1e-8:
        raise ValueError('reference initial energy or schedule differs')
    if seed is None:
        drift=float(np.max(np.abs(vals[:,1]-vals[0,1])))
        if drift>1e-9:raise ValueError('force-free no-thermostat kinetic energy drift')
        return {'max_energy_drift_kj_mol':drift,'initial_energy_kj_mol':float(vals[0,1])}
    return [float(vals[i,1]/GROMACS_KBT) for i in STEPS]


def main():
    p=argparse.ArgumentParser()
    for name in ('gumol','gmx','work-dir','output'):p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT);actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256'];library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0';header=actual.parent.parent/'include/nblib/basicdefinitions.h'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:raise ValueError('unpinned reference engine')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True);resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():raise ValueError('unexpected reference library')
    constants=header.read_text()
    if not re.search(r'BOLTZMANN\s*=\s*1\.380649e-23',constants) or not re.search(r'AVOGADRO\s*=\s*6\.02214076e23',constants):raise ValueError('unexpected reference thermal constants')
    batches=generator.seed_batches()
    if FIXTURE.read_text()!=generator.fixture() or json.loads(LABELS.read_text())!=batches:raise ValueError('fixture or seed labels differ from generator')
    files=[Path(__file__).resolve(),Path(generator.__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),PROTOCOL,FIXTURE,LABELS,TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_csvr_seed_batches.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock']
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml');files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files};binaries={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library,header)}
    base=args.work_dir.resolve();base.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'running','failure':None,'input_sha256':pins,'executables_and_header_sha256':binaries,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(base),'batches':{},'limitations':'Post-discrepancy targeted conditional kinetic marginal, fixed cell and force-free; seed independence not established.'}
    def save():
        t=args.output.with_name(args.output.name+'.tmp');t.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');os.replace(t,args.output)
    save()
    try:
        report['no_thermostat_control']=run_gromacs(None,base/'control',gmx,env);save()
        for batch in batches['gumol']:
            gseeds=batches['gumol'][batch];rseeds=batches['gromacs'][batch];n=len(gseeds)
            if len(rseeds)!=n:raise ValueError('batch sizes differ')
            info={'planned_per_engine':n,'gromacs_completed':0,'errors':[]};report['batches'][batch]=info;save()
            directory=base/batch;directory.mkdir();(directory/'gumol-seeds.txt').write_text(''.join(f'{s}\n' for s in gseeds))
            cmd=[str(gumol),str(FIXTURE),str(directory/'gumol-seeds.txt')]
            proc=subprocess.run(cmd,cwd=directory,env=env,text=True,capture_output=True,timeout=120,errors='replace')
            (directory/'gumol.log').write_text(proc.stdout+'\n'+proc.stderr)
            if proc.returncode:raise RuntimeError('Gumol batch failed: '+proc.stderr[-2500:])
            data=json.loads(proc.stdout)
            if set(data)!={'schema_version','dof','thermal_energy_kj_mol','draws'} or data['schema_version']!=1 or data['dof']!=10 or len(data['draws'])!=n or abs(data['thermal_energy_kj_mol']/GROMACS_KBT-1)>1e-6:raise ValueError('invalid Gumol batch metadata')
            g=np.asarray([d['energy_kbt'] for d in data['draws']],dtype=float)
            if [d['seed'] for d in data['draws']]!=gseeds or g.shape!=(n,3) or not np.isfinite(g).all() or np.any(g<0) or np.max(np.abs(g[:,0]-EXPECTED_K/GROMACS_KBT))>1e-6:raise ValueError('invalid Gumol draws or initial kinetic energy')
            r=[None]*n
            # The first declared seed is included after verifying the reference setup.
            r[0]=run_gromacs(rseeds[0],directory/'0000',gmx,env);info['gromacs_completed']=1;save()
            with ThreadPoolExecutor(max_workers=4) as pool:
                futures={pool.submit(run_gromacs,rseeds[i],directory/f'{i:04d}',gmx,env):i for i in range(1,n)}
                for future in as_completed(futures):
                    i=futures[future]
                    try:r[i]=future.result();info['gromacs_completed']+=1
                    except Exception as e:info['errors'].append({'index':i,'seed':rseeds[i],'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()})
                    if info['gromacs_completed']%64==0 or info['errors']:save()
                    if info['gromacs_completed']%256==0:print(batch,info['gromacs_completed'],'of',n,flush=True)
            if info['errors'] or info['gromacs_completed']!=n:raise RuntimeError('failed or missing GROMACS runs in '+batch)
            r=np.asarray(r,dtype=float)
            if r.shape!=(n,3) or not np.isfinite(r).all() or np.max(np.abs(r[:,0]-EXPECTED_K/GROMACS_KBT))>1e-8:raise ValueError('invalid GROMACS batch')
            info['gumol_thermal_energy_kj_mol']=data['thermal_energy_kj_mol'];info['initial_energy_kbt']={'gumol':float(g[0,0]),'gromacs':float(r[0,0])}
            info['results']={}
            for label,values in [('gumol',g),('gromacs',r)]:
                info['results'][label]={str(step):assess(values[:,idx],float(values[0,0]),step) for idx,step in [(1,1),(2,100)]}
            save()
        if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or any(bonded.sha(Path(k))!=v for k,v in binaries.items()):raise ValueError('input or executable changed during comparison')
        paths=sorted(f for f in base.rglob('*') if f.is_file());manifest=base/'artifact-manifest.sha256'
        with manifest.open('w') as handle:
            for f in paths:handle.write(bonded.sha(f)+'  '+str(f.relative_to(base))+'\n')
        report['artifact_manifest']={'relative_path':manifest.name,'sha256':bonded.sha(manifest),'entries':len(paths)}
        report['status']='completed'
    except Exception as e:report['status']='incomplete';report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    save();print('status',report['status'],flush=True)
    if report['status']!='completed':raise SystemExit(1)


if __name__=='__main__':main()
