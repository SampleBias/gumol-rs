#!/usr/bin/env python3
"""Larger disjoint-seed replication of targeted 2 fs CSVR comparisons."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import subprocess
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_csvr_targeted as prior

ROOT=prior.ROOT
GATE=prior.GATE
PROTOCOL=GATE/'CSVR_MULTISEED_REPLICATION_PROTOCOL.md'
PREVIOUS=GATE/'csvr-multiseed-targeted-reference.json'
COUNT=2048
CONFIG={'gro':prior.GRO_OLD,'count':COUNT,'gumol_start':50001,'gmx_start':60001}


def targeted_intervals(gumol,reference):
    if len(gumol)!=COUNT or len(reference)!=COUNT:raise ValueError('expected 2048 samples per engine')
    x=np.asarray([s['velocities_nm_ps'] for s in gumol],dtype=float);y=np.asarray([s['velocities_nm_ps'] for s in reference],dtype=float)
    if x.shape!=(COUNT,3,4,3) or y.shape!=(COUNT,3,4,3) or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('invalid velocity ensembles')
    endpoints=[]
    for label,atom,axis in prior.TARGETS:
        a,b=x[:,2,atom,axis],y[:,2,atom,axis];u=float(np.var(a,ddof=1)/COUNT);v=float(np.var(b,ddof=1)/COUNT);variance=u+v
        if not math.isfinite(variance) or variance<=0:raise ValueError('degenerate targeted variance')
        df=variance*variance/((u*u+v*v)/(COUNT-1));difference=float(a.mean()-b.mean());se=math.sqrt(variance);lower=difference-2.15*se;upper=difference+2.15*se
        if df<COUNT-1-1e-8:raise ValueError('unexpected Welch degrees of freedom')
        endpoints.append({'label':label,'step':100,'gumol_mean_nm_ps':float(a.mean()),'gromacs_mean_nm_ps':float(b.mean()),'difference_nm_ps':difference,'standard_error_nm_ps':se,'welch_df':df,'interval_nm_ps':[lower,upper],'margin_nm_ps':[-.02,.02],'passed':lower>-.02 and upper<.02})
    return {'status':'passed' if all(e['passed'] for e in endpoints) else 'inconclusive','multiplier':2.15,'endpoints':endpoints}


def main():
    p=argparse.ArgumentParser()
    for n in ('gumol','gmx','work-dir','output'):p.add_argument('--'+n,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    previous=json.loads(PREVIOUS.read_text())
    if previous.get('status')!='completed' or previous['datasets']['original']['targeted_intervals']['status']!='inconclusive':raise ValueError('prior targeted result missing or different')
    for k,digest in previous['input_sha256'].items():
        if bonded.sha(ROOT/k)!=digest:raise ValueError('prior input changed: '+k)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT);actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256'];library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:raise ValueError('unpinned reference')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True);resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():raise ValueError('unexpected reference library')
    binaries={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    if binaries!=previous['executables_sha256']:raise ValueError('executables differ from targeted run')
    files=[Path(__file__).resolve(),Path(prior.__file__).resolve(),PROTOCOL,PREVIOUS,prior.PROTOCOL,prior.GRO_OLD,prior.original.TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_csvr_targeted_ensemble.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock']
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml');files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files};base=args.work_dir.resolve();base.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'running','failure':None,'input_sha256':pins,'executables_sha256':binaries,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(base),'planned':COUNT,'completed':0,'gumol_seed_range':[50001,52048],'gromacs_seed_range':[60001,62048],'errors':[],'limitations':'Post-result targeted replication; intervals rely on seed independence and variance/distribution approximations; not general production validation.'}
    def save():
        temp=args.output.with_name(args.output.name+'.tmp');temp.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');os.replace(temp,args.output)
    save()
    try:
        g=[None]*COUNT;r=[None]*COUNT
        idx,a,b=prior.run_sample(0,CONFIG,base,gumol,gmx,env);g[idx]=a;r[idx]=b;report['completed']=1;save()
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures={pool.submit(prior.run_sample,i,CONFIG,base,gumol,gmx,env):i for i in range(1,COUNT)}
            for future in as_completed(futures):
                i=futures[future]
                try:
                    idx,a,b=future.result();g[idx]=a;r[idx]=b;report['completed']+=1
                except Exception as e:report['errors'].append({'index':i,'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()})
                if report['completed']%64==0 or report['errors']:save()
                if report['completed']%128==0:print('replication',report['completed'],'of',COUNT,flush=True)
        if report['errors'] or report['completed']!=COUNT:raise RuntimeError('failed or missing replicate samples')
        initial=np.asarray([[float(v) for v in line[20:].split()[:3]] for line in CONFIG['gro'].read_text().splitlines()[2:6]])
        report['point_comparison']=prior.point_comparison(g,r,initial);report['targeted_intervals']=targeted_intervals(g,r);report['descriptive_blocks']=[]
        for block in range(COUNT//64):
            summary=prior.point_comparison(g[block*64:(block+1)*64],r[block*64:(block+1)*64],initial)
            failed=[c for c in summary['checks'] if not c['passed']]
            report['descriptive_blocks'].append({'block':block+1,'status':summary['status'],'failed_checks':len(failed),'max_error':summary['max_error'],'target_velocity_checks':[c for c in summary['checks'] if c['quantity']=='velocities_nm_ps' and c['step']==100 and tuple(c['index'][1:]) in ((0,0),(2,1),(3,1))]})
        if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or any(bonded.sha(Path(k))!=v for k,v in binaries.items()):raise ValueError('inputs changed during comparison')
        report['artifact_sha256']={str(f.relative_to(base)):bonded.sha(f) for f in sorted(base.rglob('*')) if f.is_file()}
        report['status']='completed'
    except Exception as e:report['status']='incomplete';report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    save();print('status',report['status'],flush=True)
    if report['status']!='completed':raise SystemExit(1)


if __name__=='__main__':main()
