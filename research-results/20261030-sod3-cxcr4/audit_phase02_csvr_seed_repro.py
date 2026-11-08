#!/usr/bin/env python3
"""Post-hoc rerun of selected seed-labelled trajectories for output reproducibility."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_csvr_targeted as targeted
import validate_phase02_csvr_replication as replication

ROOT=targeted.ROOT;GATE=targeted.GATE
RECORDS=[('targeted',GATE/'csvr-multiseed-targeted-reference.json',(0,255,511)),('replication',GATE/'csvr-multiseed-replication-reference.json',(0,1023,2047))]
LIMITS={'positions_nm':1e-10,'velocities_nm_ps':1e-10,'forces_kj_mol_nm':1e-9,'box_nm':1e-10,'pressure_bar':1e-8,'kinetic_kj_mol':1e-9,'position_virial_kj_mol':1e-8,'applied_scale':1e-12}


def difference(a,b):
    out={}
    if set(a)!=set(b):raise ValueError('sample fields differ')
    for key in a:
        x,y=np.asarray(a[key],dtype=float),np.asarray(b[key],dtype=float)
        if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all() or key not in LIMITS:raise ValueError('invalid sample field '+key)
        out[key]=float(np.max(np.abs(x-y)))
    return {'status':'passed' if all(v<=LIMITS[k] for k,v in out.items()) else 'failed','max_error':out}


def main():
    p=argparse.ArgumentParser()
    for n in ('gumol','gmx','work-dir','output'):p.add_argument('--'+n,type=Path,required=True)
    args=p.parse_args();env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True);base=args.work_dir.resolve();base.mkdir(parents=True,exist_ok=False)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:raise ValueError('unexpected reference engine')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True)
    resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():raise ValueError('unexpected reference library')
    paths=[Path(__file__).resolve(),Path(targeted.__file__).resolve(),Path(replication.__file__).resolve(),*[x[1] for x in RECORDS]]
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in paths};binaries={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'executables_sha256':binaries,'artifact_directory':str(base),'cases':[],'limitations':'Post-hoc reruns of selected seeds verify repeatability and extraction, not independent validation or the seed-independence assumption.'}
    try:
        for name,path,indices in RECORDS:
            record=json.loads(path.read_text())
            if record['status']!='completed' or any(record['executables_sha256'].get(k)!=h for k,h in binaries.items()):raise ValueError('source record or executable mismatch')
            config=targeted.DATASETS['original'] if name=='targeted' else replication.CONFIG
            source=Path(record['artifact_directory']);prefix='original/' if name=='targeted' else ''
            dest=base/name;dest.mkdir()
            for index in indices:
                stem=f'{prefix}{index:04d}/';d=source/stem
                for file in ('command-01.log','reference-position.xvg','reference-velocity.xvg','reference-force.xvg','reference-box.xvg','reference-pressure.xvg','reference-kinetic.xvg'):
                    if bonded.sha(d/file)!=record['artifact_sha256'][stem+file]:raise ValueError('source artifact hash differs: '+stem+file)
                obj=json.JSONDecoder().raw_decode((d/'command-01.log').read_text())[0]
                oldg=targeted.original.validate_sample(obj,2.,config['gumol_start']+index);oldr=targeted.validate_ref(d,'reference',2.,config['gro'])
                _,newg,newr=targeted.run_sample(index,config,dest,gumol,gmx,env)
                report['cases'].append({'study':name,'index':index,'gumol_seed':config['gumol_start']+index,'gromacs_seed':config['gmx_start']+index,'gumol':difference(oldg,newg),'gromacs':difference(oldr,newr)})
        if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or any(bonded.sha(Path(k))!=v for k,v in binaries.items()):raise ValueError('input changed during audit')
        report['artifact_sha256']={str(f.relative_to(base)):bonded.sha(f) for f in sorted(base.rglob('*')) if f.is_file()}
        report['status']='passed' if all(c['gumol']['status']=='passed' and c['gromacs']['status']=='passed' for c in report['cases']) else 'failed'
    except Exception as e:report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    if report['status']!='passed':raise SystemExit(1)


if __name__=='__main__':main()
