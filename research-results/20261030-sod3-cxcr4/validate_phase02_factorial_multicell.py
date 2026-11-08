#!/usr/bin/env python3
"""Compare four feedback/order arms on two new periodic dimer cells."""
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
import generate_phase02_factorial_multicell as generator
import prepare_phase02_barostat_factorial as prepare
import validate_phase02_barostat_factorial as factorial
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_legacy_start_scale as prior
import validate_phase02_sync_multi_crossing as multi

ROOT, GATE = bonded.ROOT, prepare.GATE
PROTOCOL = GATE/'BAROSTAT_FACTORIAL_MULTICELL_PROTOCOL.md'
EXAMPLE = GATE/'barostat-factorial-multicell-example.rs.txt'
PATCH = GATE/'barostat-factorial-experimental.patch'
FIXTURES = {name:GATE/f'factorial-multicell-{name}.gro' for name in generator.BOXES}
STEPS = tuple(range(41))
PRESSURE_CONVERSION = 16.60538783
MODES = factorial.MODES


def validate_reference(ref, dt, name):
    result={}
    for key, cols in [('position',13),('velocity',13),('force',13),('box',7),('pressure',10)]:
        a=np.asarray(ref[key],dtype=float)
        if a.shape!=(41,cols) or not np.isfinite(a).all() or np.max(np.abs(a[:,0]-np.arange(41)*dt/1000))>1e-10:
            raise ValueError('invalid reference '+key)
        result[key]=a
    boxes=result['box'][:,1:4]
    if np.any(boxes<=0) or np.max(np.abs(result['box'][:,4:]))>1e-12 or np.max(np.abs(boxes[0]-generator.BOXES[name]))>1e-12:
        raise ValueError('invalid reference box')
    rows=FIXTURES[name].read_text().splitlines()
    positions=np.asarray([[float(v) for v in row[20:].split()[:3]] for row in rows[2:6]])
    delta=result['position'][0,1:].reshape(4,3)-positions
    delta-=boxes[0]*np.rint(delta/boxes[0])
    if positions.shape!=(4,3) or np.max(np.abs(delta))>1e-9:
        raise ValueError('reference fixture positions differ')
    return result


def compare(data, ref, dt, mode):
    if not isinstance(data,dict) or set(data)!={'schema_version','dt_fs','virial','order','frames'} or data['schema_version']!=1 or data['dt_fs']!=dt or (data['virial'],data['order'])!=mode or len(data['frames'])!=41:
        raise ValueError('invalid arm identity')
    max_err={}; failed={}; count={}; first_failure={}; frames=[]
    observables=[('positions_nm','position',1e-6),('velocities_nm_ps','velocity',1e-4),('forces_kj_mol_nm','force',1e-5),('box_nm','box',1e-6)]
    if mode==('on','late'):
        observables.append(('pressure_bar','pressure',0.005))
    for step,f in enumerate(data['frames']):
        if f['step']!=step or not math.isfinite(f['time_ps']) or abs(f['time_ps']-step*dt/1000)>1e-10:
            raise ValueError('invalid Gumol timestamp')
        values={}
        for key,shape in [('positions_nm',(4,3)),('velocities_nm_ps',(4,3)),('forces_kj_mol_nm',(4,3)),('box_nm',(3,)),('pressure_bar',(3,3)),('position_virial_kj_mol',(3,3)),('actual_position_virial_kj_mol',(3,3)),('applied_scale',(3,3))]:
            a=np.asarray(f[key],dtype=float)
            if a.shape!=shape or not np.isfinite(a).all():
                raise ValueError('invalid Gumol '+key)
            values[key]=a
        scale=values['applied_scale']
        if np.any(values['box_nm']<=0) or np.any(np.diag(scale)<=0) or np.max(np.abs(scale-np.diag(np.diag(scale))))>1e-12:
            raise ValueError('invalid scale or box')
        frames.append(values)
        for gkey,rkey,limit in observables:
            actual=values[gkey].ravel(); expected=ref[rkey][step,1:1+len(actual)]
            delta=(actual-expected).reshape(-1)
            if gkey=='positions_nm':
                delta=delta.reshape(4,3); box=ref['box'][step,1:4]; delta-=box*np.rint(delta/box);delta=delta.ravel()
            errs=np.abs(delta); max_err[gkey]=max(max_err.get(gkey,0.),float(np.max(errs)))
            indices=np.flatnonzero(errs>limit);failed[gkey]=failed.get(gkey,0)+len(indices);count[gkey]=count.get(gkey,0)+len(errs)
            if len(indices) and gkey not in first_failure:
                i=int(indices[0]);first_failure[gkey]={'step':step,'index':i,'error':float(errs[i]),'limit':limit}
    for step in range(40):
        if np.max(np.abs(np.diag(frames[step]['applied_scale'])-frames[step+1]['box_nm']/frames[step]['box_nm']))>1e-12:
            raise ValueError('recorded scale differs from cell')
    sens={'initial_max_force_kj_mol_nm':float(np.max(np.abs(frames[0]['forces_kj_mol_nm']))),
          'initial_max_velocity_nm_ps':float(np.max(np.abs(frames[0]['velocities_nm_ps']))),
          'max_scale_change':float(max(np.max(np.abs(np.diag(f['applied_scale'])-1)) for f in frames)),
          'max_provisional_impulse_kj_mol':float(max(np.max(np.abs(f['position_virial_kj_mol'])) for f in frames)),
          'max_actual_impulse_kj_mol':float(max(np.max(np.abs(f['actual_position_virial_kj_mol'])) for f in frames))}
    if sens['initial_max_force_kj_mol_nm']<=1e-5 or sens['initial_max_velocity_nm_ps']<=1e-5 or sens['max_scale_change']<=1e-6 or sens['max_provisional_impulse_kj_mol']<=1e-8 or sens['max_actual_impulse_kj_mol']<=1e-8:
        raise ValueError('fixture lacks sensitivity')
    positions=np.asarray([f['positions_nm'] for f in frames]);boxes=np.asarray([f['box_nm'] for f in frames]);velocity=np.asarray([f['velocities_nm_ps'] for f in frames])
    if float(np.max(np.abs(velocity*(dt/1000)/boxes[:,None,:])))>=0.1:
        raise ValueError('velocity displacement exceeds cadence bound')
    crossings={label:multi.first_crossing(positions,boxes,atom,axis,STEPS) for label,atom,axis in [('C1_x',0,0),('C2_y',2,1)]}
    return {'status':'passed' if all(v==0 for v in failed.values()) else 'failed','max_error':max_err,'failed_checks':failed,'check_counts':count,'first_failure':first_failure,'sensitivity':sens,'crossings':crossings}


def reference_crossings(ref,dt):
    pos=ref['position'][:,1:].reshape(41,4,3);box=ref['box'][:,1:4];vel=ref['velocity'][:,1:].reshape(41,4,3)
    if float(np.max(np.abs(vel*(dt/1000)/box[:,None,:])))>=0.1:
        raise ValueError('reference velocity exceeds cadence bound')
    result={label:multi.first_crossing(pos,box,atom,axis,STEPS) for label,atom,axis in [('C1_x',0,0),('C2_y',2,1)]}
    if any(v is None for v in result.values()):
        raise ValueError('required reference crossing absent')
    return result


def paired(arms):
    controls=factorial.factor_checks(arms)
    on=arms['on_late']['frames'][0];off=arms['off_late']['frames'][0]
    volume=float(np.prod(on['box_nm']));impulse=np.asarray(on['position_virial_kj_mol'],dtype=float)
    delta=np.asarray(on['pressure_bar'])-np.asarray(off['pressure_bar'])
    expected=2*impulse*PRESSURE_CONVERSION/volume
    error=float(np.max(np.abs(delta-expected)))
    if error>1e-8:
        raise ValueError('initial virial feedback does not equal candidate impulse over volume')
    return {'factor_checks':controls,'volume_nm3':volume,'initial_virial_kj_mol':impulse.tolist(),'pressure_difference_bar':delta.tolist(),'pressure_volume_bar_nm3':(delta*volume).tolist(),'formula_error_bar':error}


def volume_check(a,b):
    va=np.asarray(a['initial_virial_kj_mol']);vb=np.asarray(b['initial_virial_kj_mol'])
    pa=np.asarray(a['pressure_volume_bar_nm3']);pb=np.asarray(b['pressure_volume_bar_nm3'])
    virial_error=float(np.max(np.abs(va-vb)));pressure_volume_error=float(np.max(np.abs(pa-pb)))
    if virial_error>1e-5 or pressure_volume_error>1e-5:
        raise ValueError(f'initial volume scaling differs: virial {virial_error}, pressure-volume {pressure_volume_error}')
    return {'virial_difference_kj_mol':virial_error,'pressure_volume_difference_bar_nm3':pressure_volume_error,'volume_ratio':b['volume_nm3']/a['volume_nm3']}


def main():
    p=argparse.ArgumentParser()
    for name in ('gumol','gmx','source','work-dir','output'):
        p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args()
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    gumol,gmx=args.gumol.resolve(strict=True),args.gmx.resolve(strict=True);clone=args.source.resolve(strict=True)
    version=subprocess.check_output([str(gmx),'--version'],env=env,text=True,stderr=subprocess.STDOUT)
    actual=Path(next(line.split(':',1)[1].strip() for line in version.splitlines() if line.startswith('Executable:'))).resolve(strict=True)
    expected=json.loads(bonded.ENVIRONMENT.read_text())['gromacs_actual_binary_sha256'];library=actual.parent.parent/'lib.AVX2_256/libgromacs_d.so.9.0.0'
    if bonded.sha(actual)!=expected or actual.parent.name!='bin.AVX2_256' or 'Precision:           double' not in version or bonded.sha(library)!=bonded.LIBRARY_SHA256:
        raise ValueError('reference identity differs')
    deps=subprocess.check_output(['ldd',str(actual)],env=env,text=True);resolved=[line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith('libgromacs_d.so.9 => ')]
    if len(resolved)!=1 or Path(resolved[0]).resolve()!=library.resolve():
        raise ValueError('reference library differs')
    for name,path in FIXTURES.items():
        if path.read_text()!=generator.generate(name): raise ValueError('fixture differs from generator: '+name)
    files=[Path(__file__).resolve(),Path(generator.__file__).resolve(),Path(prepare.__file__).resolve(),Path(factorial.__file__).resolve(),Path(bonded.__file__).resolve(),Path(phase.__file__).resolve(),Path(prior.__file__).resolve(),Path(multi.__file__).resolve(),PROTOCOL,EXAMPLE,PATCH,multi.TOP,bonded.ENVIRONMENT,ROOT/'Cargo.toml',ROOT/'Cargo.lock',*FIXTURES.values()]
    for crate in ('gumol-core','gumol-sim','gumol-input'):
        files.append(ROOT/crate/'Cargo.toml');files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files}
    original=(ROOT/prepare.REL).read_text();patched=prepare.factorial_source(original)
    expected_patch=''.join(difflib.unified_diff(original.splitlines(True),patched.splitlines(True),fromfile='a/'+str(prepare.REL),tofile='b/'+str(prepare.REL)))
    if PATCH.read_text()!=expected_patch or (clone/prepare.REL).read_text()!=patched or (clone/'examples/phase2_factorial_multicell.rs').read_text()!=EXAMPLE.read_text():
        raise ValueError('experimental source differs')
    for f in files:
        rel=f.relative_to(ROOT)
        if rel.parts[0] in ('gumol-core','gumol-sim','gumol-input') and rel!=prepare.REL and bonded.sha(clone/rel)!=bonded.sha(f):
            raise ValueError('temporary source differs: '+str(rel))
    for rel in ('Cargo.toml','Cargo.lock'):
        if bonded.sha(clone/rel)!=bonded.sha(ROOT/rel): raise ValueError('temporary manifest differs')
    binaries={str(f):bonded.sha(f) for f in (gumol,gmx,actual,library)}
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'patched_source_sha256':bonded.sha(clone/prepare.REL),'executables_sha256':binaries,'gromacs_version':version,'numpy_version':np.__version__,'environment':{'OMP_NUM_THREADS':'1','RAYON_NUM_THREADS':'1'},'artifact_directory':str(args.work_dir),'commands':[],'cases':[],'volume_checks':{},'limitations':'Four-arm exploratory synchronized prototype; synthetic two-dimer orthorhombic cases, no thermostat or production validation.'}
    try:
        base=args.work_dir;base.mkdir(parents=True,exist_ok=False)
        def run(command,data=None):
            command=[str(x) for x in command];report['commands'].append(command)
            r=subprocess.run(command,cwd=base,env=env,input=data,text=True,capture_output=True,timeout=120,errors='replace')
            (base/f"command-{len(report['commands']):03}.log").write_text(r.stdout+'\n'+r.stderr)
            if r.returncode: raise RuntimeError(f'command failed {command}: {r.stderr[-2500:]}')
            return r
        for name in generator.BOXES:
            for dt in (1.,2.):
                tag=f'{name}-{int(dt)}fs';case={'box':name,'dt_fs':dt,'errors':[],'comparison':{}};report['cases'].append(case);arms={}
                for v,o in MODES:
                    try: arms[v+'_'+o]=json.loads(run([gumol,FIXTURES[name],str(dt),v,o]).stdout)
                    except Exception as e: case['errors'].append({'stage':'arm '+v+'_'+o,'type':type(e).__name__,'message':str(e)})
                try:
                    mdp=prior.mdp(dt).replace('nsteps = 10','nsteps = 40').replace('ref-p = 100 100','ref-p = 110 90')
                    (base/(tag+'.mdp')).write_text(mdp)
                    pre=run([gmx,'grompp','-f',tag+'.mdp','-c',FIXTURES[name],'-p',multi.TOP,'-o',tag+'.tpr','-po',tag+'-processed.mdp','-maxwarn','2'])
                    if len(re.findall(r'WARNING \d+ \[',pre.stderr))!=2 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in pre.stderr or 'You are not using center of mass motion removal' not in pre.stderr or not re.search(r'Number of degrees of freedom in T-Coupling group (?:System|rest) is 10\.00',pre.stderr):
                        raise ValueError('unexpected preprocessing warnings or degrees of freedom')
                    processed=(base/(tag+'-processed.mdp')).read_text()
                    settings=[('integrator','md-vv'),('dt',str(dt/1000.)),('nsteps','40'),('comm-mode','none'),('pcoupl','Berendsen'),('pcoupltype','semiisotropic'),('tau-p','1.3'),('compressibility','0.003 0.003'),('ref-p','110 90'),('nstpcouple','1'),('nstlist','1'),('rlist','1.0'),('verlet-buffer-tolerance','-1'),('pbc','xyz'),('rvdw','0.8'),('vdwtype','Cut-off'),('vdw-modifier','None'),('rcoulomb','0.8'),('coulombtype','Cut-off'),('coulomb-modifier','None'),('DispCorr','no'),('nstxout','1'),('nstvout','1'),('nstfout','1'),('nstenergy','1'),('nstcalcenergy','1'),('gen-vel','no'),('continuation','yes'),('tcoupl','no')]
                    for key,value in settings:
                        if len(re.findall(r'(?mi)^'+re.escape(key)+r'\s*=\s*'+re.escape(value)+r'\s*$',processed))!=1: raise ValueError('processed setting differs: '+key)
                    run([gmx,'mdrun','-s',tag+'.tpr','-deffnm',tag,'-nt','1','-nb','cpu'])
                    log=(base/(tag+'.log')).read_text()
                    if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d',log) or re.search(r'(?i)lincs (?:warning|failure)',log): raise ValueError('reference constraint path differs')
                    run([gmx,'traj','-s',tag+'.tpr','-f',tag+'.trr','-ox',tag+'-position.xvg','-ov',tag+'-velocity.xvg','-of',tag+'-force.xvg','-ob',tag+'-box.xvg','-xvg','none','-fp'],'0\n')
                    ref={kind:phase.rows(base/(tag+'-'+kind+'.xvg'),41,cols) for kind,cols in [('position',13),('velocity',13),('force',13),('box',7)]}
                    names=[f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ'];run([gmx,'energy','-f',tag+'.edr','-o',tag+'-pressure.xvg','-xvg','xmgrace','-dp'],'\n'.join(names)+'\n0\n')
                    text=(base/(tag+'-pressure.xvg')).read_text();legends=re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$',text,re.M)
                    if legends!=[(str(i),n) for i,n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text: raise ValueError('pressure labels differ')
                    ref['pressure']=phase.rows(base/(tag+'-pressure.xvg'),41,10);ref=validate_reference(ref,dt,name)
                    case['reference_crossings']=reference_crossings(ref,dt)
                    for mode in MODES:
                        label='_'.join(mode)
                        if label in arms:
                            try: case['comparison'][label]=compare(arms[label],ref,dt,mode)
                            except Exception as e: case['errors'].append({'stage':'compare '+label,'type':type(e).__name__,'message':str(e)})
                    if len(arms)==4:
                        case['paired']=paired(arms)
                    positive=case['comparison'].get('on_late',{})
                    if positive.get('crossings')!=case['reference_crossings']: raise ValueError('positive and reference crossings differ')
                except Exception as e:
                    case['errors'].append({'stage':'reference or controls','type':type(e).__name__,'message':str(e)})
        for dt in (1.,2.):
            try:
                a=next(c['paired'] for c in report['cases'] if c['box']=='compact' and c['dt_fs']==dt)
                b=next(c['paired'] for c in report['cases'] if c['box']=='extended' and c['dt_fs']==dt)
                report['volume_checks'][str(dt)]=volume_check(a,b)
            except Exception as e:
                report['volume_checks'][str(dt)]={'error':str(e)}
        if any(bonded.sha(ROOT/name)!=h for name,h in pins.items()) or any(bonded.sha(Path(name))!=h for name,h in binaries.items()) or (clone/prepare.REL).read_text()!=patched:
            raise ValueError('input changed during comparison')
        report['artifact_sha256']={f.name:bonded.sha(f) for f in sorted(base.iterdir()) if f.is_file()}
        report['status']='passed' if len(report['cases'])==4 and all(not c['errors'] and len(c['comparison'])==4 and c['comparison']['on_late']['status']=='passed' for c in report['cases']) and all('error' not in v for v in report['volume_checks'].values()) else 'failed'
    except Exception as e:
        report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    for c in report['cases']: print(c['box'],c['dt_fs'],c['errors'])
    if report['status']!='passed': raise SystemExit(1)


if __name__=='__main__': main()
