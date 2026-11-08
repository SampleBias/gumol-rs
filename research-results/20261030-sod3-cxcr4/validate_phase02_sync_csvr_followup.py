#!/usr/bin/env python3
"""Prospective stochastic CSVR/variable-cell ensemble reference comparison."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase

ROOT = bonded.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
OLD = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'
GRO, TOP = OLD/'sync-multi-crossing.gro', OLD/'sync-multi-crossing.top'
PROTOCOL = GATE/'CSVR_VARIABLE_CELL_FOLLOWUP_PROTOCOL.md'
ORIGINAL_PROTOCOL = GATE/'CSVR_VARIABLE_CELL_PROTOCOL.md'
ORIGINAL_RESULT = GATE/'sync-csvr-reference.json'
SEEDS = tuple(range(6001,6257))
STEPS = (0,50,100)


def mdp(dt,seed):
    text=phase.mdp(dt,'on')
    replacements=(('nsteps = 1','nsteps = 100'),('tau-p = 1.25','tau-p = 1.3'),
        ('compressibility = 0.005 0.005','compressibility = 0.003 0.003'),
        ('ref-p = 150 75','ref-p = 110 90'),('rvdw = 1.0','rvdw = 0.8'),
        ('rcoulomb = 1.0','rcoulomb = 0.8'),('nstenergy = 1','nstenergy = 50'),
        ('nstlog = 1','nstlog = 50'),('nstxout = 1','nstxout = 50'),
        ('nstvout = 1','nstvout = 50'),('nstfout = 1','nstfout = 50'),
        ('tcoupl = no',f'tcoupl = v-rescale\ntc-grps = System\ntau-t = 0.5\nref-t = 300\nnsttcouple = 1\nld-seed = {seed}'))
    for old,new in replacements:
        if text.count(old)!=1:
            raise ValueError('base reference configuration changed')
        text=text.replace(old,new)
    return text


def validate_sample(data, dt, seed):
    if set(data)!={'schema_version','dt_fs','seed','frames'} or data['schema_version']!=1 or data['dt_fs']!=dt or data['seed']!=seed or len(data['frames'])!=3:
        raise ValueError('unexpected Gumol reference data')
    shapes={'positions_nm':(4,3),'velocities_nm_ps':(4,3),'forces_kj_mol_nm':(4,3),'box_nm':(3,),
            'pressure_bar':(3,3),'position_virial_kj_mol':(3,3),'applied_scale':(3,3)}
    result={key:[] for key in shapes}
    result['kinetic_kj_mol']=[]
    for step,frame in zip(STEPS,data['frames']):
        if set(frame)!={'step','time_ps','kinetic_kj_mol',*shapes} or frame['step']!=step or not math.isfinite(frame['time_ps']) or abs(frame['time_ps']-step*dt/1000)>1e-10:
            raise ValueError('invalid Gumol frame or time')
        for key,shape in shapes.items():
            value=np.asarray(frame[key],dtype=float)
            if value.shape!=shape or not np.isfinite(value).all():
                raise ValueError('invalid Gumol '+key)
            result[key].append(value)
        energy=frame['kinetic_kj_mol']
        if not math.isfinite(energy) or energy<0:
            raise ValueError('invalid Gumol kinetic energy')
        result['kinetic_kj_mol'].append(energy)
    result={key:np.asarray(value) for key,value in result.items()}
    if np.any(result['box_nm']<=0) or np.max(np.abs(result['forces_kj_mol_nm']))<1e-5 or np.max(np.abs(result['box_nm'][-1]-result['box_nm'][0]))<1e-5:
        raise ValueError('fixture does not exercise forces and cell scaling')
    return result


def summarize(actual,reference, initial):
    if len(actual)!=256 or len(reference)!=256:
        raise ValueError('expected 256 run labels per engine')
    checks=[]
    limits={'box_nm':5e-5,'positions_nm':0.002,'velocities_nm_ps':0.02,
            'forces_kj_mol_nm':0.05,'kinetic_kj_mol':1.5,'pressure_bar':0.75}
    for key,limit in limits.items():
        arrays=[]
        for source in (actual,reference):
            data=np.asarray([v[key] for v in source],dtype=float)
            if not np.isfinite(data).all():
                raise ValueError('non-finite ensemble data')
            if key=='positions_nm':
                boxes=np.asarray([v['box_nm'] for v in source])[:,:,None,:]
                delta=data-initial[None,None,:,:]
                delta-=boxes*np.rint(delta/boxes)
                if np.any(np.abs(delta)>=0.25*boxes):
                    raise ValueError('ambiguous image displacement in ensemble')
                data=initial[None,None,:,:]+delta
            arrays.append(data)
        means=[np.mean(a,axis=0) for a in arrays]
        errors=[np.std(a,axis=0,ddof=1)/math.sqrt(len(a)) for a in arrays]
        for index in np.ndindex(means[0].shape):
            x,y=float(means[0][index]),float(means[1][index])
            checks.append({'quantity':key,'index':list(index),'step':STEPS[index[0]],
                           'gumol_mean':x,'gromacs_mean':y,'gumol_seed_se':float(errors[0][index]),
                           'gromacs_seed_se':float(errors[1][index]),'error':abs(x-y),'limit':limit,'passed':abs(x-y)<=limit})
    return {'status':'passed' if all(x['passed'] for x in checks) else 'failed',
            'checks':checks,'max_error':{key:max(c['error'] for c in checks if c['quantity']==key) for key in limits}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--gumol',type=Path,required=True)
    p.add_argument('--gmx',type=Path,required=True)
    p.add_argument('--work-dir',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')}
    env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256']
    library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:
        raise ValueError('unpinned reference engine')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True)
    resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():
        raise ValueError('unexpected reference library')
    files=[Path(__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),PROTOCOL,ORIGINAL_PROTOCOL,ORIGINAL_RESULT,GRO,TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_sync_csvr_reference.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'gumol-core/Cargo.toml',ROOT/'gumol-sim/Cargo.toml']
    for crate in ('gumol-core','gumol-sim'):
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(path.relative_to(ROOT)):bonded.sha(path) for path in files}
    identities={'gumol':bonded.sha(gumol),'gmx_launcher':bonded.sha(gmx),'gmx_binary':bonded.sha(actual),'gmx_library':bonded.sha(library)}
    base=args.work_dir.resolve()
    base.mkdir(parents=True,exist_ok=False)
    initial=np.asarray([[float(v) for v in line[20:].split()[:3]] for line in GRO.read_text().splitlines()[2:6]])
    cases=[]
    def run(cmd, data=None):
        result=subprocess.run([str(x) for x in cmd],cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
        if result.returncode:
            raise RuntimeError(f'command failed: {cmd}\n{result.stderr[-4000:]}')
        return result
    for dt in (2.,):
        gumol_samples,ref_samples=[],[]
        for seed in SEEDS:
            name=f'{int(dt)}fs-{seed}'
            (base/(name+'.mdp')).write_text(mdp(dt,seed))
            g=validate_sample(json.loads(run([gumol,GRO,str(dt),str(seed)]).stdout),dt,seed)
            gumol_samples.append(g)
            pre=run([gmx,'grompp','-f',name+'.mdp','-c',GRO,'-p',TOP,'-o',name+'.tpr','-po',name+'-processed.mdp','-maxwarn','2'])
            if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=2 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or 'You are not using center of mass motion removal' not in pre.stderr or 'Number of degrees of freedom in T-Coupling group System is 10.00' not in pre.stderr:
                raise ValueError('unexpected reference warnings or degrees of freedom')
            processed=(base/(name+'-processed.mdp')).read_text()
            for key,value in [('integrator','md-vv'),('tcoupl','v-rescale'),('nsttcouple','1'),('tau-t','0.5'),('ref-t','300'),('ld-seed',str(seed)),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('rvdw','0.8'),('nstxout','50')]:
                if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',processed))!=1:
                    raise ValueError('processed reference setting differs: '+key)
            run([gmx,'mdrun','-s',name+'.tpr','-deffnm',name,'-nt','1','-nb','cpu'])
            log=(base/(name+'.log')).read_text()
            if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log) or re.search(r'(?i)lincs warning',log):
                raise ValueError('reference integrator/constraints differ or warned')
            run([gmx,'traj','-s',name+'.tpr','-f',name+'.trr','-ox',name+'-position.xvg','-ov',name+'-velocity.xvg','-of',name+'-force.xvg','-ob',name+'-box.xvg','-xvg','none','-fp'],'0\n')
            refs={kind:np.asarray(phase.rows(base/(name+'-'+kind+'.xvg'),3,cols)) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
            names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
            run([gmx,'energy','-f',name+'.edr','-o',name+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
            text=(base/(name+'-pressure.xvg')).read_text()
            legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
            if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                raise ValueError('reference pressure labels/units differ')
            pressure=np.asarray(phase.rows(base/(name+'-pressure.xvg'),3,10))
            run([gmx,'energy','-f',name+'.edr','-o',name+'-kinetic.xvg','-xvg','xmgrace','-dp'],'Kinetic-En.\n0\n')
            text=(base/(name+'-kinetic.xvg')).read_text()
            if '@ s0 legend "Kinetic En."' not in text or '@    yaxis  label "(kJ/mol)"' not in text:
                raise ValueError('reference kinetic energy label/units differ')
            kinetic=np.asarray(phase.rows(base/(name+'-kinetic.xvg'),3,2))
            for value in [*refs.values(),pressure,kinetic]:
                if not np.allclose(value[:,0],np.asarray(STEPS)*dt/1000,rtol=0,atol=1e-8):
                    raise ValueError('reference time schedule differs')
            box=np.asarray(refs['box'])
            if np.any(box[:,1:4]<=0) or np.max(np.abs(box[:,4:]))>1e-12:
                raise ValueError('reference cell is not orthorhombic')
            ref_samples.append({'positions_nm':refs['position'][:,1:].reshape(3,4,3),
                'velocities_nm_ps':refs['velocity'][:,1:].reshape(3,4,3),
                'forces_kj_mol_nm':refs['force'][:,1:].reshape(3,4,3),'box_nm':box[:,1:4],
                'pressure_bar':pressure[:,1:].reshape(3,3,3),'kinetic_kj_mol':kinetic[:,1]})
        comparison=summarize(gumol_samples,ref_samples,initial)
        cases.append({'dt_fs':dt,'comparison':comparison})
    if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or bonded.sha(gumol)!=identities['gumol'] or bonded.sha(gmx)!=identities['gmx_launcher'] or bonded.sha(actual)!=identities['gmx_binary'] or bonded.sha(library)!=identities['gmx_library']:
        raise ValueError('reference inputs changed during comparison')
    status='passed' if all(c['comparison']['status']=='passed' for c in cases) else 'failed'
    report={'schema_version':1,'status':status,'input_sha256':pins,'executables':identities,
            'gromacs_version':version,'numpy_version':np.__version__,'seeds':list(SEEDS),
            'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(base),
            'artifact_sha256':{p.name:bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()},
            'cases':cases,'limitations':'Short synthetic ensemble means; not thermodynamic, membrane or production validation.'}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if status!='passed':
        raise SystemExit(1)

if __name__=='__main__':
    main()
