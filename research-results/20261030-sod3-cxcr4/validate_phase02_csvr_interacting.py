#!/usr/bin/env python3
"""Prospective interacting constrained-CSVR comparison with pinned GROMACS."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import validate_phase02_bonded_forces as bonded

ROOT, GATE = bonded.ROOT, bonded.GATE
GRO = GATE/'sync-multi-crossing.gro'
TOP = GATE/'csvr-interacting.top'
MDP = GATE/'csvr-interacting.mdp.in'
SEEDS = (17,42,1234,2027,76543)
R = 0.00831446261815324  # kJ mol^-1 K^-1
THRESHOLDS = (2.5,5.,7.5)


def check_processed_mdp(text, seed):
    expected={'integrator':'md-vv','dt':'0.002','nsteps':'120000',
              'nstcalcenergy':'10','nstenergy':'10','comm-mode':'none',
              'ld-seed':str(seed),'pbc':'xyz','tcoupl':'v-rescale',
              'nsttcouple':'1','tc-grps':'System','tau-t':'0.1','ref-t':'300',
              'pcoupl':'no','gen-vel':'no','constraint-algorithm':'lincs',
              'lincs-order':'8','lincs-iter':'2'}
    seen={}
    for line in text.splitlines():
        if line.lstrip().startswith(';') or '=' not in line:
            continue
        key,value=line.split('=',1)
        key=key.strip()
        if key in expected:
            if key in seen:
                raise ValueError('duplicate processed reference setting')
            seen[key]=value.split(';',1)[0].strip()
    if seen!=expected:
        raise ValueError('processed reference settings differ from the protocol')


def summarize(samples):
    if len(samples) != 10000 or any(not math.isfinite(v) or v < 0 for v in samples):
        raise ValueError('invalid energy samples')
    mean = math.fsum(samples)/len(samples)
    variance = math.fsum((v-mean)**2 for v in samples)/len(samples)
    cdf = [sum(v <= x for v in samples)/len(samples) for x in THRESHOLDS]
    return {'count':len(samples),'mean':mean,'variance':variance,'cdf':cdf}


def evaluate(gumol, reference):
    if len(gumol) != 5 or len(reference) != 5:
        raise ValueError('expected five trajectories per engine')
    individual = {name:[summarize(replica) for replica in data] for name,data in [('gumol',gumol),('gromacs',reference)]}
    def pool(replicas):
        return [value for sample in replicas for value in sample]
    def aggregate(data):
        # Equal-size replicas make the pooled moments and empirical CDF direct.
        values = pool(data)
        mean = math.fsum(values)/len(values)
        return {'count':len(values),'mean':mean,'variance':math.fsum((v-mean)**2 for v in values)/len(values),
                'cdf':[sum(v<=x for v in values)/len(values) for x in THRESHOLDS]}
    pooled = {'gumol':aggregate(gumol),'gromacs':aggregate(reference)}
    canonical = {'mean':5.,'variance':5.,'cdf':[1.-math.exp(-x)*sum(x**j/math.factorial(j) for j in range(5)) for x in THRESHOLDS]}
    checks = []
    def add(name, actual, target, limit):
        delta = abs(actual-target)
        checks.append({'name':name,'actual':actual,'reference':target,'absolute_error':delta,'limit':limit,'passed':delta<=limit})
    for name in ('gumol','gromacs'):
        add(name+'.mean',pooled[name]['mean'],5.,0.5)
        add(name+'.variance',pooled[name]['variance'],5.,1.0)
        for i,x in enumerate(THRESHOLDS):
            add(f'{name}.cdf[{x}]',pooled[name]['cdf'][i],canonical['cdf'][i],0.06)
    add('between.mean',pooled['gumol']['mean'],pooled['gromacs']['mean'],0.6)
    add('between.variance',pooled['gumol']['variance'],pooled['gromacs']['variance'],1.2)
    for i,x in enumerate(THRESHOLDS):
        add(f'between.cdf[{x}]',pooled['gumol']['cdf'][i],pooled['gromacs']['cdf'][i],0.08)
    return {'status':'passed' if all(c['passed'] for c in checks) else 'failed','individual':individual,'pooled':pooled,'canonical':canonical,'checks':checks}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gumol',required=True,type=Path)
    parser.add_argument('--gmx',required=True,type=Path)
    parser.add_argument('--work-dir',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')}
    env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256']
    library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:
        raise ValueError('reference engine does not match pinned build')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True)
    resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():
        raise ValueError('unexpected reference library')
    files=[Path(__file__).resolve(),Path(bonded.__file__).resolve(),GATE/'CSVR_INTERACTING_GROMACS_PROTOCOL.md',GATE/'CSVR_INTERACTING_GROMACS_SETUP.md',GATE/'CSVR_MULTISEED_GROMACS_PROTOCOL.md',GRO,TOP,MDP,bonded.ENVIRONMENT,ROOT/'examples/phase2_csvr_interacting.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'gumol-core/Cargo.toml',ROOT/'gumol-sim/Cargo.toml']
    for crate in ('gumol-core','gumol-sim'):
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(p.relative_to(ROOT)):bonded.sha(p) for p in files}
    identities={'gumol':bonded.sha(gumol),'gromacs_launcher':bonded.sha(gmx),'gromacs_actual':bonded.sha(actual),'gromacs_library':bonded.sha(library)}
    base=args.work_dir.resolve()
    base.mkdir(parents=True,exist_ok=False)
    commands=[]
    def run(command, data=None):
        cmd=[str(x) for x in command]
        commands.append(cmd)
        p=subprocess.run(cmd,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
        (base/f'command-{len(commands):03}.log').write_text(p.stdout+'\n'+p.stderr)
        if p.returncode:
            raise RuntimeError(f'command failed {cmd}: {p.stderr[-3000:]}')
        return p
    gumol_data,ref_data=[],[]
    gumol_nonzero,reference_nonzero=0,0
    diagnostics=[]
    template=MDP.read_text()
    if template.count('SEED') != 1:
        raise ValueError('unexpected mdp seed placeholder')
    for seed in SEEDS:
        name=f'seed-{seed}'
        (base/(name+'.mdp')).write_text(template.replace('SEED',str(seed)))
        produced=json.loads(run([gumol,GRO,str(seed)]).stdout)
        if set(produced)!={'schema_version','seed','dof','samples','max_bond_error_angstrom','nonzero_lj_samples'} or produced['schema_version']!=1 or produced['seed']!=seed or produced['dof']!=10 or not 0 <= produced['max_bond_error_angstrom'] < 1e-6:
            raise ValueError('unexpected Gumol fixture, DOF or constraint output')
        gumol_data.append(produced['samples'])
        gumol_nonzero+=produced['nonzero_lj_samples']
        diagnostics.append({'seed':seed,'gumol_max_bond_error_angstrom':produced['max_bond_error_angstrom'],'gumol_nonzero_lj_samples':produced['nonzero_lj_samples']})
        pre=run([gmx,'grompp','-f',name+'.mdp','-c',GRO,'-p',TOP,'-o',name+'.tpr','-po',name+'-processed.mdp','-maxwarn','1'])
        if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=1 or 'You are not using center of mass motion removal' not in pre.stderr or 'Number of degrees of freedom in T-Coupling group System is 10.00' not in pre.stderr:
            raise ValueError('unexpected GROMACS warning or degrees of freedom')
        processed=(base/(name+'-processed.mdp')).read_text()
        check_processed_mdp(processed,seed)
        for key,value in [('rlist','0.9'),('verlet-buffer-tolerance','-1'),('vdw-modifier','Potential-shift-Verlet')]:
            if len(re.findall(r'(?m)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',processed))!=1:
                raise ValueError('reference interaction or list setting changed')
        if len(re.findall(r'NOTE \d+ \[',pre.stderr))!=1 or 'verlet-buffer-pressure-tolerance is ignored' not in pre.stderr:
            raise ValueError('unexpected GROMACS note')
        run([gmx,'mdrun','-s',name+'.tpr','-deffnm',name,'-nt','1','-nb','cpu'])
        log=(base/(name+'.log')).read_text()
        if 'Using the modular simulator.' not in log or 'LINCS: A Linear Constraint Solver' not in log or re.search(r'(?i)lincs warning',log):
            raise ValueError('reference integrator/constraint path changed or warned')
        run([gmx,'energy','-f',name+'.edr','-o',name+'-kinetic.xvg','-xvg','xmgrace','-dp'],'Kinetic-En.\nLJ-(SR)\n0\n')
        text=(base/(name+'-kinetic.xvg')).read_text()
        if '@ s0 legend "LJ (SR)"' not in text or '@ s1 legend "Kinetic En."' not in text or '@    yaxis  label "(kJ/mol)"' not in text:
            raise ValueError('reference energy units or legend changed')
        rows=[[float(v) for v in line.split()] for line in text.splitlines() if line.strip() and not line.lstrip().startswith(('#','@'))]
        if len(rows)!=12001 or any(len(row)!=3 or not all(math.isfinite(x) for x in row) or abs(row[0]-i*.02)>1e-6 for i,row in enumerate(rows)):
            raise ValueError('unexpected reference energy time schedule')
        ref_data.append([row[2]/(R*300.) for row in rows[2001:]])
        reference_nonzero+=sum(abs(row[1])>1e-8 for row in rows[2001:])
    result=evaluate(gumol_data,ref_data)
    result['interaction_sensitivity']={'gumol_nonzero_samples':gumol_nonzero,'gromacs_nonzero_samples':reference_nonzero,'minimum':500}
    if gumol_nonzero<500 or reference_nonzero<500:
        result['status']='failed'
    if any(bonded.sha(ROOT/p)!=h for p,h in pins.items()) or bonded.sha(gumol)!=identities['gumol'] or bonded.sha(gmx)!=identities['gromacs_launcher'] or bonded.sha(actual)!=identities['gromacs_actual'] or bonded.sha(library)!=identities['gromacs_library']:
        raise ValueError('source or executable changed during comparison')
    report={'schema_version':1,'status':result['status'],'protocol':'CSVR_INTERACTING_GROMACS_PROTOCOL.md','input_sha256':pins,
            'executable_sha256':identities,'gromacs_version':version,'seeds':SEEDS,'commands':commands,'diagnostics':diagnostics,
            'reference_warning':'COM motion removal deliberately disabled; one warning per seed; one fixed-buffer note per seed','artifact_directory':str(base),
            'artifact_sha256':{p.name:bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()},'result':result,
            'limitations':'Correlated kinetic-energy samples in an interacting fixed-cell dimer fixture; no membrane, pressure coupling or production validation.'}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if result['status']!='passed':
        raise SystemExit(1)

if __name__=='__main__':
    main()
