#!/usr/bin/env python3
"""Conditional one-step CSVR/SETTLE timing comparison against pinned GROMACS."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import traceback
import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_scaled_force_pressure as force_pressure
import validate_phase02_sync_barostat as water

ROOT=bonded.ROOT
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL=GATE/'CSVR_WATER_PHASE_PROTOCOL.md'
GRO=water.GRO
TOP=force_pressure.TOP
SEEDS=tuple(range(8011,8019))


def mdp(dt,seed):
    text=phase.mdp(dt,'on')
    replacements=[('tau-p = 1.25','tau-p = 1.3'),('compressibility = 0.005 0.005','compressibility = 0.003 0.003'),
        ('ref-p = 150 75','ref-p = 110 90'),('rvdw = 1.0','rvdw = 0.8'),('rcoulomb = 1.0','rcoulomb = 0.8')]
    if seed is not None:
        replacements.append(('tcoupl = no',f'tcoupl = v-rescale\ntc-grps = System\ntau-t = 0.5\nref-t = 300\nnsttcouple = 1\nld-seed = {seed}'))
    for old,new in replacements:
        if text.count(old)!=1:
            raise ValueError('unexpected base MD settings')
        text=text.replace(old,new)
    return text


def fit_scale(start,ref,dt):
    x0=float(start['positions_nm'][3][0])
    v0=float(start['velocities_nm_ps'][3][0])
    force=float(start['forces_kj_mol_nm'][3][0])
    if not all(math.isfinite(v) for v in (x0,v0,force)) or abs(v0)<=0.001:
        raise ValueError('insensitive probe initial state')
    scale=float(ref['box'][1,1]/ref['box'][0,1])
    x1=float(ref['position'][1,10])
    delta_t=dt/1000.
    fitted=((x1/scale-x0)/delta_t-0.5*delta_t*force/12.)/v0
    if not math.isfinite(fitted) or not 0.1<=fitted<=5.0:
        raise ValueError('unsupported fitted stochastic scale')
    return fitted


def compare(g,ref,dt,fit_x):
    if g.get('schema_version')!=1 or g.get('dt_fs')!=dt or len(g.get('frames',[]))!=2:
        raise ValueError('invalid Gumol output')
    checks=[]
    def add(name,step,index,a,b,limit):
        if not math.isfinite(float(a)) or not math.isfinite(float(b)):
            raise ValueError('non-finite comparison')
        error=abs(float(a)-float(b))
        checks.append({'quantity':name,'step':step,'index':index,'gumol':float(a),'reference':float(b),
                       'error':error,'limit':limit,'passed':error<=limit})
    for step,frame in enumerate(g['frames']):
        if frame['step']!=step or abs(frame['time_ps']-step*dt/1000.)>1e-10:
            raise ValueError('invalid Gumol frame schedule')
        for gkey,rkey,limit in [('positions_nm','position',1e-6),('velocities_nm_ps','velocity',1e-4),
                                ('forces_kj_mol_nm','force',1e-5),('box_nm','box',1e-6)]:
            values=np.asarray(frame[gkey],dtype=float).ravel()
            target=ref[rkey][step,1:1+len(values)]
            if values.shape!=target.shape:
                raise ValueError('reference shape differs')
            for index,(a,b) in enumerate(zip(values,target)):
                if fit_x and gkey=='positions_nm' and step==1 and index==9:
                    continue
                add(gkey,step,index,a,b,limit)
    for index,(a,b) in enumerate(zip(np.asarray(g['frames'][0]['pressure_bar']).ravel(),ref['pressure'][0,1:])):
        add('pressure_bar',0,index,a,b,0.005)
    return {'status':'passed' if all(c['passed'] for c in checks) else 'failed','checks':checks,
            'max_error':{kind:max(c['error'] for c in checks if c['quantity']==kind) for kind in
                         ('positions_nm','velocities_nm_ps','forces_kj_mol_nm','box_nm','pressure_bar')}}


def check_sensitivity(results):
    if len(results) != len(SEEDS)+1 or results[0]['seed'] is not None:
        raise ValueError('missing control or seed results')
    sensitivity={'maximum_scale_change':max(abs(v['fitted_scale']-1.) for v in results[1:]),
                 'maximum_pressure_change_bar':max(v['pressure_change_bar'] for v in results[1:]),
                 'maximum_force_change_kj_mol_nm':max(v['final_force_change_kj_mol_nm'] for v in results[1:])}
    passed=(sensitivity['maximum_scale_change']>0.02 and any(
        v['pressure_change_bar']>1e-5 and v['final_force_change_kj_mol_nm']>1e-6 for v in results[1:]))
    return passed,sensitivity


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
    files=[Path(__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),Path(force_pressure.__file__).resolve(),Path(water.__file__).resolve(),PROTOCOL,GRO,TOP,bonded.ENVIRONMENT,ROOT/'examples/phase2_csvr_water_phase.rs',ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'gumol-core/Cargo.toml',ROOT/'gumol-sim/Cargo.toml']
    for crate in ('gumol-core','gumol-sim'):
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(path.relative_to(ROOT)):bonded.sha(path) for path in files}
    identities={'gumol':bonded.sha(gumol),'gmx_launcher':bonded.sha(gmx),'gmx_binary':bonded.sha(actual),'gmx_library':bonded.sha(library)}
    base=args.work_dir.resolve()
    base.mkdir(parents=True,exist_ok=False)
    commands=[]
    def run(cmd,data=None):
        cmd=[str(v) for v in cmd]
        commands.append(cmd)
        result=subprocess.run(cmd,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
        (base/f'command-{len(commands):03}.log').write_text(result.stdout+'\n'+result.stderr)
        if result.returncode:
            raise RuntimeError('failed '+repr(cmd)+'\n'+result.stderr[-4000:])
        return result
    cases=[]
    try:
        for dt in (1.,2.):
            baseline=json.loads(run([gumol,GRO,str(dt),'1.0']).stdout)
            if baseline.get('velocity_scale') != 1.0 or not math.isfinite(baseline.get('initial_temperature',float('nan'))) or baseline['initial_temperature'] <= 1e-10:
                raise ValueError('invalid Gumol control scale or temperature')
            if abs(baseline['frames'][0]['velocities_nm_ps'][3][0])<=0.001:
                raise ValueError('initial probe x velocity is too small')
            results=[]
            for seed in (None,*SEEDS):
                name=f'{int(dt)}fs-'+('control' if seed is None else str(seed))
                (base/(name+'.mdp')).write_text(mdp(dt,seed))
                pre=run([gmx,'grompp','-f',name+'.mdp','-c',GRO,'-p',TOP,'-o',name+'.tpr','-po',name+'-processed.mdp','-maxwarn','2'])
                if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=1 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 9\.00',pre.stderr):
                    raise ValueError('unexpected reference warnings or degrees of freedom')
                proc=(base/(name+'-processed.mdp')).read_text()
                expected_settings=[('integrator','md-vv'),('dt',str(dt/1000.)),('nsteps','1'),('comm-mode','none'),
                    ('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),
                    ('compressibility','0.003 0.003'),('ref-p','110 90'),('nstpcouple','1'),
                    ('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),
                    ('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),
                    ('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),
                    ('nstxout','1'),('nstvout','1'),('nstfout','1'),('nstenergy','1'),('nstcalcenergy','1'),
                    ('gen-vel','no'),('continuation','yes'),('tcoupl','no' if seed is None else 'v-rescale')]
                for key,value in expected_settings:
                    if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',proc))!=1:
                        raise ValueError('processed reference setting differs: '+key)
                if seed is not None:
                    for key,value in [('ld-seed',str(seed)),('tau-t','0.5'),('ref-t','300'),('nsttcouple','1')]:
                        if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',proc))!=1:
                            raise ValueError('processed thermostat setting differs: '+key)
                run([gmx,'mdrun','-s',name+'.tpr','-deffnm',name,'-nt','1','-nb','cpu'])
                log=(base/(name+'.log')).read_text()
                if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*settle\s+\d',log) or re.search(r'(?i)settle (?:warning|failure)',log):
                    raise ValueError('reference constraint or integration path differs')
                run([gmx,'traj','-s',name+'.tpr','-f',name+'.trr','-ox',name+'-position.xvg','-ov',name+'-velocity.xvg','-of',name+'-force.xvg','-ob',name+'-box.xvg','-xvg','none','-fp'],'0\n')
                ref={kind:np.asarray(phase.rows(base/(name+'-'+kind+'.xvg'),2,cols)) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
                names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
                run([gmx,'energy','-f',name+'.edr','-o',name+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
                text=(base/(name+'-pressure.xvg')).read_text()
                legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
                if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                    raise ValueError('reference pressure labels or units differ')
                ref['pressure']=np.asarray(phase.rows(base/(name+'-pressure.xvg'),2,10))
                for value in ref.values():
                    if not np.allclose(value[:,0],[0.,dt/1000.],rtol=0,atol=1e-9):
                        raise ValueError('reference time differs')
                if np.any(ref['box'][:,1:4]<=0) or np.max(np.abs(ref['box'][:,4:]))>1e-12:
                    raise ValueError('non-orthorhombic reference box')
                scale=1. if seed is None else fit_scale(baseline['frames'][0],ref,dt)
                result=baseline if seed is None else json.loads(run([gumol,GRO,str(dt),format(scale,'.17g')]).stdout)
                if result.get('velocity_scale') != scale or result.get('initial_temperature') != baseline['initial_temperature']:
                    raise ValueError('Gumol conditional scale or initial temperature differs')
                compared=compare(result,ref,dt,seed is not None)
                pressure_change=float(np.max(np.abs(np.asarray(result['frames'][0]['pressure_bar'])-np.asarray(baseline['frames'][0]['pressure_bar']))))
                force_change=float(np.max(np.abs(np.asarray(result['frames'][1]['forces_kj_mol_nm'])-np.asarray(baseline['frames'][1]['forces_kj_mol_nm']))))
                results.append({'seed':seed,'fitted_scale':scale,'pressure_change_bar':pressure_change,
                                'final_force_change_kj_mol_nm':force_change,'comparison':compared})
            sensitive,sensitivity=check_sensitivity(results)
            cases.append({'dt_fs':dt,'status':'passed' if sensitive and all(x['comparison']['status']=='passed' for x in results) else 'failed',
                          'sensitivity':sensitivity,'runs':results})
        if any(bonded.sha(ROOT/k)!=v for k,v in pins.items()) or bonded.sha(gumol)!=identities['gumol'] or bonded.sha(gmx)!=identities['gmx_launcher'] or bonded.sha(actual)!=identities['gmx_binary'] or bonded.sha(library)!=identities['gmx_library']:
            raise ValueError('source or executable changed during comparison')
        status='passed' if all(case['status']=='passed' for case in cases) else 'failed'
        failure=None
    except Exception as error:
        status='failed'
        failure={'error':str(error),'traceback':traceback.format_exc()}
    report={'schema_version':1,'status':status,'failure':failure,'protocol':str(PROTOCOL.relative_to(ROOT)),
            'input_sha256':pins,'executables':identities,'gromacs_version':version,'seeds':list(SEEDS),
            'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'commands':commands,
            'artifact_directory':str(base),'artifact_sha256':{p.name:bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()},
            'cases':cases,'limitations':'Conditional fitted-scale one-step synthetic check; not stochastic, membrane or production validation.'}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if status!='passed':
        raise SystemExit(1)

if __name__=='__main__':
    main()
