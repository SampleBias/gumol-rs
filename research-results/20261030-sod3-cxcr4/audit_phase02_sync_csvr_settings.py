#!/usr/bin/env python3
"""Post-hoc audit of saved, hash-pinned GROMACS processed configurations."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def check_config(text, dt, seed):
    expected={'integrator':'md-vv','dt':str(dt/1000),'nsteps':'100',
              'comm-mode':'none','ld-seed':str(seed),'nstxout':'50','nstvout':'50','nstfout':'50',
              'nstlog':'50','nstcalcenergy':'1','nstenergy':'50','nstlist':'1','pbc':'xyz',
              'verlet-buffer-tolerance':'-1','rlist':'1.0','coulombtype':'Cut-off','rcoulomb':'0.8',
              'vdwtype':'Cut-off','vdw-modifier':'None','rvdw':'0.8','DispCorr':'no',
              'tcoupl':'v-rescale','nsttcouple':'1','tc-grps':'System','tau-t':'0.5','ref-t':'300',
              'pcoupl':'Berendsen','pcoupltype':'semiisotropic','nstpcouple':'1','tau-p':'1.3',
              'compressibility':'0.003 0.003','ref-p':'110 90','gen-vel':'no','constraints':'none',
              'constraint-algorithm':'Lincs','continuation':'yes'}
    observed={}
    for line in text.splitlines():
        if line.lstrip().startswith(';') or '=' not in line:
            continue
        key,value=line.split('=',1)
        key=key.strip()
        if key in expected:
            if key in observed:
                raise ValueError('duplicate processed setting: '+key)
            observed[key]=value.split(';',1)[0].strip()
    if observed!=expected:
        raise ValueError('processed settings differ: '+str({k:(expected.get(k),observed.get(k)) for k in expected if expected.get(k)!=observed.get(k)}))
    return len(expected)


def main():
    reports=['sync-csvr-reference.json','sync-csvr-followup-reference.json']
    audits=[]
    for name in reports:
        path=GATE/name
        report=json.loads(path.read_bytes())
        base=Path(report['artifact_directory'])
        count=0
        minimum_force=float('inf')
        minimum_cell_change=float('inf')
        for case in report['cases']:
            dt=case['dt_fs']
            for seed in report['seeds']:
                artifact=f'{int(dt)}fs-{seed}-processed.mdp'
                file=base/artifact
                digest=hashlib.sha256(file.read_bytes()).hexdigest()
                if digest!=report['artifact_sha256'][artifact]:
                    raise ValueError('processed artifact differs from saved comparison hash')
                count+=check_config(file.read_text(),dt,seed)
                series=[]
                for kind,columns in [('force',13),('box',7)]:
                    artifact_name=f'{int(dt)}fs-{seed}-{kind}.xvg'
                    raw=(base/artifact_name).read_bytes()
                    if hashlib.sha256(raw).hexdigest()!=report['artifact_sha256'][artifact_name]:
                        raise ValueError('reference trajectory extraction differs from recorded hash')
                    rows=[[float(v) for v in line.split()] for line in raw.decode().splitlines() if line.strip() and not line.lstrip().startswith(('#','@'))]
                    if len(rows)!=3 or any(len(row)!=columns or not all(math.isfinite(x) for x in row) for row in rows):
                        raise ValueError('invalid reference sensitivity data')
                    series.append(rows)
                force=max(abs(v) for row in series[0] for v in row[1:])
                cell_change=max(abs(series[1][2][i]-series[1][0][i]) for i in range(1,4))
                if force<=1e-5 or cell_change<=1e-5:
                    raise ValueError('reference trajectory lacks force or cell sensitivity')
                minimum_force=min(minimum_force,force)
                minimum_cell_change=min(minimum_cell_change,cell_change)
        audits.append({'comparison':name,'comparison_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                       'processed_files':len(report['seeds'])*len(report['cases']),'settings_checked':count,
                       'minimum_per_run_max_force_kj_mol_nm':minimum_force,
                       'minimum_per_run_max_cell_change_nm':minimum_cell_change})
    engine=Path('/tmp/gumol-07-gromacs-reference/bin/gmx_d')
    first=json.loads((GATE/reports[0]).read_bytes())
    if hashlib.sha256(engine.read_bytes()).hexdigest()!=first['executables']['gmx_launcher']:
        raise ValueError('reference launcher differs from original comparison')
    old=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')}
    env['OMP_NUM_THREADS']='1'
    version=subprocess.check_output([str(engine),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    binary=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    library=binary.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if hashlib.sha256(binary.read_bytes()).hexdigest()!=first['executables']['gmx_binary'] or hashlib.sha256(library.read_bytes()).hexdigest()!=first['executables']['gmx_library']:
        raise ValueError('reference binary or library differs from original comparison')
    warnings=[]
    with tempfile.TemporaryDirectory(prefix='gumol-csvr-reference-audit-') as temp:
        directory=Path(temp)
        for comparison,dt,seed in [(reports[0],1.,5001),(reports[1],2.,6001)]:
            report=json.loads((GATE/comparison).read_bytes())
            input_mdp=Path(report['artifact_directory'])/f'{int(dt)}fs-{seed}.mdp'
            if hashlib.sha256(input_mdp.read_bytes()).hexdigest()!=report['artifact_sha256'][input_mdp.name]:
                raise ValueError('reference input differs from recorded hash')
            result=subprocess.run([str(engine),'grompp','-f',str(input_mdp),'-c',str(old/'sync-multi-crossing.gro'),
                '-p',str(old/'sync-multi-crossing.top'),'-o',str(directory/f'{seed}.tpr'),
                '-po',str(directory/f'{seed}.mdp'),'-maxwarn','2'],cwd=directory,env=env,text=True,capture_output=True,check=False)
            if result.returncode or len(re.findall(r'WARNING \d+ \[',result.stderr))!=2 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in result.stderr or 'You are not using center of mass motion removal' not in result.stderr or 'Number of degrees of freedom in T-Coupling group System is 10.00' not in result.stderr:
                raise ValueError('post-hoc reference warnings or degrees of freedom differ')
            check_config((directory/f'{seed}.mdp').read_text(),dt,seed)
            warnings.append({'comparison':comparison,'dt_fs':dt,'seed':seed,'stderr':result.stderr})
    result={'schema_version':1,'status':'passed','kind':'post-hoc-processed-reference-settings-audit',
            'auditor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'audits':audits,
            'posthoc_reference_warning_repeats':warnings,
            'limitations':'Post-hoc audit of saved configuration bytes; not an independent trajectory or production validation.'}
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
