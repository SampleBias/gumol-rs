#!/usr/bin/env python3
"""Compare four isolated virial/order arms with a fresh GROMACS reference."""
import argparse
import difflib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import traceback

import numpy as np
import prepare_phase02_barostat_factorial as prepare
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_scaled_force_pressure as force_pressure
import validate_phase02_sync_barostat as water
import validate_phase02_legacy_start_scale as prior

ROOT, GATE = bonded.ROOT, prepare.GATE
PROTOCOL = GATE/'BAROSTAT_FACTORIAL_PROTOCOL.md'
EXAMPLE = GATE/'barostat-factorial-example.rs.txt'
PATCH = GATE/'barostat-factorial-experimental.patch'
MODES = (('off', 'early'), ('off', 'late'), ('on', 'early'), ('on', 'late'))


def compare(data, reference, dt, mode):
    if set(data) != {'schema_version','dt_fs','virial','order','frames'} or data['schema_version'] != 1 or data['dt_fs'] != dt or (data['virial'],data['order']) != mode or len(data['frames']) != 11:
        raise ValueError('invalid arm identity')
    shapes = {'position': (11,13), 'velocity': (11,13), 'force': (11,13), 'box': (11,7), 'pressure': (11,10)}
    refs = {}
    for key, shape in shapes.items():
        a = np.asarray(reference[key], dtype=float)
        if a.shape != shape or not np.isfinite(a).all() or np.max(np.abs(a[:,0]-np.arange(11)*dt/1000)) > 1e-10:
            raise ValueError('invalid reference '+key)
        refs[key] = a
    if np.any(refs['box'][:,1:4] <= 0) or np.max(np.abs(refs['box'][:,4:])) > 1e-12:
        raise ValueError('invalid reference box')
    checks, frames = [], []
    for step, f in enumerate(data['frames']):
        if f['step'] != step or not math.isfinite(f['time_ps']) or abs(f['time_ps']-step*dt/1000)>1e-10:
            raise ValueError('invalid timestamp')
        parsed = {}
        for key,shape in [('positions_nm',(4,3)),('velocities_nm_ps',(4,3)),('forces_kj_mol_nm',(4,3)),('box_nm',(3,)),('pressure_bar',(3,3)),('position_virial_kj_mol',(3,3)),('actual_position_virial_kj_mol',(3,3)),('applied_scale',(3,3))]:
            a=np.asarray(f[key],dtype=float)
            if a.shape != shape or not np.isfinite(a).all():
                raise ValueError('invalid '+key)
            parsed[key]=a
        scale=parsed['applied_scale']
        if np.any(parsed['box_nm']<=0) or np.any(np.diag(scale)<=0) or np.max(np.abs(scale-np.diag(np.diag(scale))))>1e-12:
            raise ValueError('invalid scale or cell')
        frames.append(parsed)
        observables=[('positions_nm','position',1e-6),('velocities_nm_ps','velocity',1e-4),('forces_kj_mol_nm','force',1e-5),('box_nm','box',1e-6)]
        if mode == ('on','late'):
            observables.append(('pressure_bar','pressure',0.005))
        for gkey,rkey,limit in observables:
            for idx,(actual,expected) in enumerate(zip(parsed[gkey].ravel(),refs[rkey][step,1:])):
                error=abs(float(actual-expected))
                checks.append({'step':step,'quantity':gkey,'index':idx,'actual':float(actual),'reference':float(expected),'error':error,'limit':limit,'passed':error<=limit})
    for step in range(10):
        if np.max(np.abs(np.diag(frames[step]['applied_scale'])-frames[step+1]['box_nm']/frames[step]['box_nm'])) > 1e-12:
            raise ValueError('recorded scale differs from cell change')
    first=frames[0]
    sensitivity={'initial_max_velocity_nm_ps':float(np.max(np.abs(first['velocities_nm_ps']))),
                 'initial_max_force_kj_mol_nm':float(np.max(np.abs(first['forces_kj_mol_nm']))),
                 'max_scale_change':float(max(np.max(np.abs(np.diag(f['applied_scale'])-1)) for f in frames)),
                 'max_provisional_impulse_kj_mol':float(max(np.max(np.abs(f['position_virial_kj_mol'])) for f in frames)),
                 'max_actual_impulse_kj_mol':float(max(np.max(np.abs(f['actual_position_virial_kj_mol'])) for f in frames))}
    if sensitivity['initial_max_velocity_nm_ps']<=1e-5 or sensitivity['initial_max_force_kj_mol_nm']<=1e-5 or sensitivity['max_scale_change']<=1e-6 or sensitivity['max_provisional_impulse_kj_mol']<=1e-8 or sensitivity['max_actual_impulse_kj_mol']<=1e-8:
        raise ValueError('insensitive fixture')
    return {'status':'passed' if all(x['passed'] for x in checks) else 'failed','checks':checks,'sensitivity':sensitivity}


def factor_checks(arms):
    def frame(virial,order,step):
        return arms[virial+'_'+order]['frames'][step]
    for virial in ('on','off'):
        a,b=frame(virial,'early',0),frame(virial,'late',0)
        for key in ('positions_nm','velocities_nm_ps','forces_kj_mol_nm','box_nm','pressure_bar','position_virial_kj_mol','applied_scale'):
            limit=1e-8 if key in ('pressure_bar','position_virial_kj_mol') else (1e-12 if key=='applied_scale' else 1e-10)
            if np.max(np.abs(np.asarray(a[key])-np.asarray(b[key])))>limit:
                raise ValueError('order arms differ before actual scale: '+key)
    for order in ('early','late'):
        a,b=frame('off',order,0),frame('on',order,0)
        for key in ('positions_nm','velocities_nm_ps','forces_kj_mol_nm','box_nm','position_virial_kj_mol'):
            limit=1e-8 if key=='position_virial_kj_mol' else 1e-10
            if np.max(np.abs(np.asarray(a[key])-np.asarray(b[key])))>limit:
                raise ValueError('virial arms differ before feedback: '+key)
    pressure_effect=float(np.max(np.abs(np.asarray(frame('on','late',0)['pressure_bar'])-np.asarray(frame('off','late',0)['pressure_bar']))))
    order_effects={v:float(np.max(np.abs(np.asarray(frame(v,'early',1)['positions_nm'])-np.asarray(frame(v,'late',1)['positions_nm'])))) for v in ('off','on')}
    if pressure_effect<=1e-7 or any(x<=1e-8 for x in order_effects.values()):
        raise ValueError('factor switch insensitive')
    return {'initial_max_feedback_difference_bar':pressure_effect,'first_step_order_position_difference_nm':order_effects}


def main():
    p=argparse.ArgumentParser()
    for name in ('gumol','gmx','source','work-dir','output'):
        p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args()
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')}
    env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True)
    clone=args.source.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256']
    library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:
        raise ValueError('reference identity differs')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True)
    resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():
        raise ValueError('reference library differs')
    if subprocess.check_output([sys.executable,str(water.GENERATOR)],text=True)!=water.GRO.read_text():
        raise ValueError('fixture differs from generator')
    files=[Path(__file__).resolve(),Path(prepare.__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),Path(force_pressure.__file__).resolve(),Path(water.__file__).resolve(),Path(prior.__file__).resolve(),PROTOCOL,EXAMPLE,PATCH,water.GENERATOR,water.GRO,force_pressure.TOP,bonded.ENVIRONMENT,ROOT/'Cargo.toml',ROOT/'Cargo.lock']
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml')
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files}
    original_source=(ROOT/prepare.REL).read_text()
    expected_source=prepare.factorial_source(original_source)
    expected_patch=''.join(difflib.unified_diff(original_source.splitlines(True),expected_source.splitlines(True),fromfile='a/'+str(prepare.REL),tofile='b/'+str(prepare.REL)))
    if PATCH.read_text()!=expected_patch:
        raise ValueError('experimental patch differs')
    if (clone/prepare.REL).read_text()!=expected_source or (clone/'examples/phase2_barostat_factorial.rs').read_text()!=EXAMPLE.read_text():
        raise ValueError('temporary experimental source differs')
    for f in files:
        rel=f.relative_to(ROOT)
        if rel.parts[0] in ('gumol-core','gumol-sim','gumol-input') and rel!=prepare.REL and bonded.sha(clone/rel)!=bonded.sha(f):
            raise ValueError('temporary source differs: '+str(rel))
    for rel in ('Cargo.toml','Cargo.lock'):
        if bonded.sha(clone/rel)!=bonded.sha(ROOT/rel):
            raise ValueError('temporary manifest differs')
    executions={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'patched_source_sha256':bonded.sha(clone/prepare.REL),'executables_sha256':executions,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(args.work_dir),'commands':[],'cases':[],'limitations':'Reused synthetic system; factorial probe is diagnostic and not production dynamics.'}
    try:
        base=args.work_dir
        base.mkdir(parents=True,exist_ok=False)
        def run(command,data=None):
            command=[str(x) for x in command]; report['commands'].append(command)
            r=subprocess.run(command,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
            (base/f"command-{len(report['commands']):03}.log").write_text(r.stdout+'\n'+r.stderr)
            if r.returncode:
                raise RuntimeError(f'command failed {command}: {r.stderr[-2500:]}')
            return r
        for dt in (1.,2.):
            name=f'{int(dt)}fs'
            mdp=prior.mdp(dt).replace('ref-p = 100 100','ref-p = 110 90')
            (base/(name+'.mdp')).write_text(mdp)
            arms={v+'_'+o:json.loads(run([gumol,water.GRO,str(dt),v,o]).stdout) for v,o in MODES}
            pre=run([gmx,'grompp','-f',name+'.mdp','-c',water.GRO,'-p',force_pressure.TOP,'-o',name+'.tpr','-po',name+'-processed.mdp','-maxwarn','2'])
            if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=1 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 9\.00',pre.stderr):
                raise ValueError('unexpected reference warnings or degrees of freedom')
            processed=(base/(name+'-processed.mdp')).read_text()
            settings=[('integrator','md-vv'),('dt',str(dt/1000.)),('nsteps','10'),('comm-mode','none'),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),('ref-p','110 90'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','1'),('nstvout','1'),('nstfout','1'),('nstenergy','1'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes'),('tcoupl','no')]
            for key,value in settings:
                if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',processed))!=1:
                    raise ValueError('processed setting differs: '+key)
            run([gmx,'mdrun','-s',name+'.tpr','-deffnm',name,'-nt','1','-nb','cpu'])
            log=(base/(name+'.log')).read_text()
            if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*settle\s+\d',log) or re.search(r'(?i)settle (?:warning|failure)',log):
                raise ValueError('reference constraint path differs')
            run([gmx,'traj','-s',name+'.tpr','-f',name+'.trr','-ox',name+'-position.xvg','-ov',name+'-velocity.xvg','-of',name+'-force.xvg','-ob',name+'-box.xvg','-xvg','none','-fp'],'0\n')
            ref={kind:phase.rows(base/(name+'-'+kind+'.xvg'),11,cols) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
            names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
            run([gmx,'energy','-f',name+'.edr','-o',name+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
            text=(base/(name+'-pressure.xvg')).read_text(); legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
            if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                raise ValueError('reference pressure labels differ')
            ref['pressure']=phase.rows(base/(name+'-pressure.xvg'),11,10)
            fixture=np.asarray([[float(v) for v in line[20:].split()][:3] for line in water.GRO.read_text().splitlines()[2:6]])
            if fixture.shape!=(4,3) or np.max(np.abs(np.asarray(ref['position'][0][1:])-fixture.ravel()))>1e-9 or np.max(np.abs(np.asarray(ref['box'][0][1:4])-3))>1e-12:
                raise ValueError('initial reference fixture differs')
            comparisons={v+'_'+o:compare(arms[v+'_'+o],ref,dt,(v,o)) for v,o in MODES}
            report['cases'].append({'dt_fs':dt,'gromacs':ref,'arms':arms,'factor_checks':factor_checks(arms),'comparison':comparisons})
        if any(bonded.sha(ROOT/name)!=h for name,h in pins.items()) or any(bonded.sha(Path(name))!=h for name,h in executions.items()) or (clone/prepare.REL).read_text()!=expected_source:
            raise ValueError('input or executable changed during comparison')
        report['artifact_sha256']={f.name:bonded.sha(f) for f in sorted(base.iterdir()) if f.is_file()}
        report['status']='passed' if all(c['comparison']['on_late']['status']=='passed' for c in report['cases']) else 'failed'
    except Exception as error:
        report['failure']={'type':type(error).__name__,'message':str(error),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(report['status'],report['failure'])
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
