#!/usr/bin/env python3
"""Post-hoc GROMACS velocity-phase checks on representative analytical seeds."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import traceback

import numpy as np
import generate_phase02_csvr_seed_batches as generator
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_csvr_seed_batches as prior

ROOT,GATE=prior.ROOT,prior.GATE
RECORD=GATE/'csvr-seed-batches-reference.json'


def main():
    p=argparse.ArgumentParser()
    for n in ('gmx','work-dir','output'):p.add_argument('--'+n,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env['OMP_NUM_THREADS']='1'
    gmx=args.gmx.resolve(strict=True);version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    lib=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0';deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True)
    resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(lib)!=bonded.LIBRARY_SHA256 or len(resolved)!=1 or Path(resolved[0]).resolve()!=lib.resolve():raise ValueError('unexpected reference binary or library')
    binaries={str(x):bonded.sha(x) for x in (gmx,actual,lib)};paths=[Path(__file__).resolve(),Path(prior.__file__).resolve(),Path(generator.__file__).resolve(),Path(phase.__file__).resolve(),RECORD,prior.FIXTURE,prior.LABELS,prior.TOP]
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in paths};base=args.work_dir.resolve();base.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'executables_sha256':binaries,'artifact_directory':str(base),'cases':[],'limitations':'Post-hoc reference velocity checks for six selected labels; not independent stochastic or production validation.'}
    try:
        rec=json.loads(RECORD.read_text())
        if rec['status']!='completed' or any(rec['executables_and_header_sha256'].get(k)!=h for k,h in binaries.items()):raise ValueError('reference record or executable differs')
        source=Path(rec['artifact_directory']);manifest=source/rec['artifact_manifest']['relative_path']
        if bonded.sha(manifest)!=rec['artifact_manifest']['sha256']:raise ValueError('reference artifact manifest mismatch')
        hashes={}
        for line in manifest.read_text().splitlines():
            h,path=line.split('  ',1)
            if path in hashes:raise ValueError('duplicate manifest entry')
            hashes[path]=h
        if len(hashes)!=rec['artifact_manifest']['entries']:raise ValueError('manifest count differs')
        seeds=generator.seed_batches()['gromacs'];initial=np.array([[.18,.01,0.],[.18,.01,0.],[0.,.18,0.],[0.,.18,0.]])
        for name,labels in seeds.items():
            seed=labels[0];old=source/name/'0000'/'kinetic.xvg';key=f'{name}/0000/kinetic.xvg'
            if bonded.sha(old)!=hashes[key]:raise ValueError('original energy artifact differs')
            d=base/name;d.mkdir();commands=[]
            def run(cmd,data=None):
                cmd=[str(x) for x in cmd];commands.append(cmd)
                q=subprocess.run(cmd,cwd=d,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
                (d/f'command-{len(commands):02d}.log').write_text(q.stdout+'\n'+q.stderr)
                if q.returncode:raise RuntimeError(f'failed {cmd}: {q.stderr[-2000:]}')
                return q
            mdp=prior.mdp(seed)
            if mdp.count('nstvout = 0')!=1:raise ValueError('unexpected base velocity schedule')
            (d/'input.mdp').write_text(mdp.replace('nstvout = 0','nstvout = 100'))
            pre=run([gmx,'grompp','-f','input.mdp','-c',prior.FIXTURE,'-p',prior.TOP,'-o','run.tpr','-po','processed.mdp','-maxwarn','1'])
            if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=1 or 'You are not using center of mass motion removal' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00',pre.stderr):raise ValueError('reference warning or degrees differ')
            proc=(d/'processed.mdp').read_text()
            for key_,value in [('integrator','md-vv'),('dt','0.002'),('nsteps','100'),('tcoupl','v-rescale'),('pcoupl','no'),('tau-t','0.5'),('ref-t','300'),('ld-seed',str(seed)),('nstvout','100')]:
                if len(re.findall(r'(?mi)^'+re.escape(key_)+r'\s*=\s*'+re.escape(value)+r'\s*$',proc))!=1:raise ValueError('processed setting differs: '+key_)
            run([gmx,'mdrun','-s','run.tpr','-deffnm','run','-nt','1','-nb','cpu']);log=(d/'run.log').read_text()
            if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log):raise ValueError('reference path differs')
            run([gmx,'traj','-s','run.tpr','-f','run.trr','-ov','velocity.xvg','-xvg','none','-fp'],'0\n')
            run([gmx,'energy','-f','run.edr','-o','kinetic.xvg','-xvg','xmgrace','-dp'],'Kinetic-En.\n0\n')
            velocity=np.asarray(phase.rows(d/'velocity.xvg',2,13));energy=np.asarray(phase.rows(d/'kinetic.xvg',101,2));old_energy=np.asarray(phase.rows(old,101,2))
            if np.max(np.abs(velocity[:,0]-[0.,.2]))>1e-9 or np.max(np.abs(energy[:,0]-np.arange(101)*.002))>1e-9:raise ValueError('output schedule differs')
            v0,v1=velocity[0,1:].reshape(4,3),velocity[1,1:].reshape(4,3);alpha=float(v1[0,0]/initial[0,0]);predicted=.5*np.einsum('a,ai,ai->',np.array([12.,1.,12.,1.]),v1,v1)
            errors={'initial_velocity_nm_ps':float(np.max(np.abs(v0-initial))),'uniform_velocity_scale_nm_ps':float(np.max(np.abs(v1-alpha*initial))),
                    'kinetic_from_velocity_kj_mol':abs(float(predicted-energy[100,1])),'rerun_kinetic_kj_mol':float(np.max(np.abs(energy[:,1]-old_energy[:,1])))}
            passed=errors['initial_velocity_nm_ps']<=1e-10 and errors['uniform_velocity_scale_nm_ps']<=1e-9 and errors['kinetic_from_velocity_kj_mol']<=1e-9 and errors['rerun_kinetic_kj_mol']<=1e-9
            report['cases'].append({'batch':name,'seed':seed,'alpha':alpha,'errors':errors,'passed':passed,'commands':commands})
        if any(bonded.sha(ROOT/k)!=h for k,h in pins.items()) or any(bonded.sha(Path(k))!=h for k,h in binaries.items()):raise ValueError('inputs changed')
        report['artifact_sha256']={str(f.relative_to(base)):bonded.sha(f) for f in sorted(base.rglob('*')) if f.is_file()}
        report['status']='passed' if len(report['cases'])==6 and all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as e:report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    if report['status']!='passed':raise SystemExit(1)


if __name__=='__main__':main()
