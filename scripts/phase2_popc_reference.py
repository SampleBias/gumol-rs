#!/usr/bin/env python3
"""Compare two retained full POPC states with the original GROMACS topology."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import phase2

ROOT=phase2.ROOT
RESEARCH=ROOT/'research-results/20261030-sod3-cxcr4'
sys.path.insert(0,str(RESEARCH))
import validate_popc_source_gromacs as source
from validate_full_popc_gromacs_strain import read_double_trr

PROTOCOL=RESEARCH/'gates/20261109/phase-02-build/prepared-popc-reference-protocol-v1.json'


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,)*2)


def compare_force(actual,expected,absolute,relative):
    if actual.shape!=(32512,3) or expected.shape!=actual.shape or not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('invalid reference force array')
    delta=np.abs(actual-expected)
    return {'components_over_limit':int(np.sum(delta>absolute+relative*np.abs(expected))),
        'maximum_error_kj_mol_nm':float(np.max(delta))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--gmx',type=Path,default=Path('/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d'))
    args=parser.parse_args();args.output=args.output.resolve();args.gmx=args.gmx.resolve()
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'runs':[],'states':[]}
    try:
        protocol=phase2.load_json(PROTOCOL.read_text())
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),PROTOCOL,source.TOP,source.GRO,args.gmx,
            Path(source.__file__).resolve(),RESEARCH/'validate_full_popc_gromacs_strain.py']
        files.extend(args.gmx.parent.parent.glob('lib.AVX2_256/libgromacs_d.so.*'))
        captures=[]
        for entry in protocol['states']:
            manifest=ROOT/entry['manifest'];path=ROOT/entry['capture']
            record=phase2.load_json(manifest.read_text())
            if record['status']!='bounded_capacity_measured' or phase2.sha(path)!=record['backends']['cpu']['output_sha256']['capture.json']:
                raise ValueError('native state differs from retained CPU capture')
            if phase2.sha(path)!=entry['capture_sha256']:raise ValueError('prospective native state pin differs')
            captures.append(phase2.load_json(path.read_text()));files.extend([manifest,path])
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GMX_MAXBACKUP='-1')
        def run(command,directory,label,answer=None):
            start=time.monotonic()
            with (directory/(label+'.stdout')).open('x') as out,(directory/(label+'.stderr')).open('x') as err:
                child=subprocess.Popen([str(x) for x in command],cwd=directory,env=env,stdout=out,stderr=err,
                    stdin=subprocess.PIPE if answer is not None else subprocess.DEVNULL,preexec_fn=limit_memory)
                if answer is not None:child.stdin.write(answer.encode());child.stdin.close()
                while True:
                    pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                    if pid:break
                    if time.monotonic()-start>180:
                        child.kill();_,status,usage=os.wait4(child.pid,0);break
                    time.sleep(.05)
            child.returncode=os.waitstatus_to_exitcode(status)
            record={'label':label,'directory':str(directory),'exit_code':child.returncode,'wall_seconds':time.monotonic()-start,'peak_rss_kib':usage.ru_maxrss}
            report['runs'].append(record)
            if child.returncode:raise ValueError(f'{label} failed; see retained stderr')
        version=subprocess.run([str(args.gmx),'--version'],env=env,capture_output=True,text=True,timeout=15)
        report['gromacs_version']=version.stdout+version.stderr
        if version.returncode or '2024.5' not in report['gromacs_version'] or 'double precision' not in report['gromacs_version']:
            raise ValueError('pinned double precision GROMACS unavailable')
        run([args.gmx,'editconf','-f',source.GRO,'-o','template.g96'],args.output,'template')
        lines=(args.output/'template.g96').read_text().splitlines();start=lines.index('POSITION')+1;stop=lines.index('END',start)
        if stop-start!=32512:raise ValueError('source coordinate identity count differs')
        values={}
        for index,capture in enumerate(captures):
            xyz=np.asarray(capture['positions_nm']);box=np.asarray(capture['box_nm'])
            if xyz.shape!=(32512,3) or box.shape!=(3,) or not np.isfinite(xyz).all() or min(box)<=2:raise ValueError('invalid native coordinates')
            for name,spacing in [('coarse',.03),('fine',.025)]:
                directory=args.output/f'state-{index}-{name}';directory.mkdir()
                formatted=['TITLE','Prepared POPC numerical reference','END','POSITION']
                formatted.extend(lines[start+i][:24]+''.join(f'{float(x):18.12f}' for x in row) for i,row in enumerate(xyz))
                formatted.extend(['END','BOX',''.join(f'{float(x):18.12f}' for x in box),'END'])
                (directory/'state.g96').write_text('\n'.join(formatted)+'\n')
                (directory/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
                (directory/'settings.mdp').write_text(source.MDP.format(spacing=spacing).replace('DispCorr = no','DispCorr = EnerPres'))
                run([args.gmx,'grompp','-f','settings.mdp','-c','state.g96','-p',source.TOP,'-o','run.tpr','-maxwarn','0'],directory,'grompp')
                run([args.gmx,'mdrun','-s','run.tpr','-deffnm','run','-ntmpi','1','-ntomp','1','-nb','cpu','-noconfout'],directory,'mdrun')
                run([args.gmx,'traj','-s','run.tpr','-f','run.trr','-of','forces.xvg','-xvg','none','-fp'],directory,'forces','0\n')
                run([args.gmx,'energy','-f','run.edr','-o','energy.xvg','-xvg','none','-dp'],directory,'energy','Potential\n0\n')
                q,cell=read_double_trr(directory/'run.trr',32512)
                delta=q-xyz;delta-=box*np.rint(delta/box)
                if np.max(np.abs(delta))>2e-11 or np.max(np.abs(cell-np.diag(box)))>2e-11:raise ValueError('reference coordinates or cell differ')
                values[index,name]=source.gromacs_values(directory)
            fine_energy,fine_force=values[index,'fine'];coarse_energy,coarse_force=values[index,'coarse']
            report['states'].append({'label':protocol['states'][index]['label'],
                'force':compare_force(np.asarray(capture['forces_kj_mol_nm']),fine_force,.01,1e-4),
                'reference_force':compare_force(coarse_force,fine_force,.001,1e-5),
                'native_energy_kj_mol':capture['energy_kj_mol'],'reference_energy_kj_mol':fine_energy})
        if not np.array_equal(captures[0]['box_nm'],captures[1]['box_nm']):raise ValueError('energy-change comparison requires the same fixed cell')
        native=captures[1]['energy_kj_mol']-captures[0]['energy_kj_mol']
        fine=values[1,'fine'][0]-values[0,'fine'][0];coarse=values[1,'coarse'][0]-values[0,'coarse'][0]
        report['energy_change']={'native_kj_mol':native,'reference_kj_mol':fine,'error':abs(native-fine),'limit':.01+1e-5*abs(fine),
            'reference_error':abs(coarse-fine),'reference_limit':.001+1e-6*abs(fine)}
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('reference inputs changed')
        passed=all(s[k]['components_over_limit']==0 for s in report['states'] for k in ['force','reference_force'])
        passed=passed and abs(native-fine)<=report['energy_change']['limit'] and abs(coarse-fine)<=report['energy_change']['reference_limit']
        report['status']='passed' if passed else 'failed_numerical_screens'
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ['status','failure','states','energy_change']},allow_nan=False))
    return int(report['status']!='passed')


if __name__=='__main__':raise SystemExit(main())
