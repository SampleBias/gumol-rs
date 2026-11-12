#!/usr/bin/env python3
"""Compare short native and original-topology GROMACS POPC trajectories."""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import time

import numpy as np
import phase2
from phase2_compare_reconstructed_popc import comparison
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-dynamics-protocol-v1.json'
RECOVERY = GATE/'published-popc-dynamics-recovery-v1.json'
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
SOURCE_TOPOLOGY = ROOT/'research-results/20261030-sod3-cxcr4/source/zenodo-popc.top'
AMBER_TOPOLOGY = ROOT/'dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop'
HISTORY = ROOT/'dev_archive/generated/phase2-hf-popc-pilot-v2-20261110/output/pilot/constraints.jsonl'
GMX = Path('/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin.AVX2_256/gmx_d')
LIBRARY = Path('/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/lib.AVX2_256/libgromacs_d.so.9')

MDP = """integrator = md-vv
dt = 0.001
nsteps = 10
nstxout = 1
nstvout = 1
nstfout = 1
nstenergy = 1
constraints = h-bonds
constraint-algorithm = lincs
lincs-order = 8
lincs-iter = 2
continuation = yes
comm-mode = none
cutoff-scheme = Verlet
nstlist = 1
rlist = 1.0
coulombtype = PME
rcoulomb = 1.0
coulomb-modifier = none
vdw-type = cut-off
vdw-modifier = none
rvdw = 1.0
DispCorr = no
pbc = xyz
pme-order = 6
fourierspacing = 0.025
ewald-rtol = 1e-9
tcoupl = no
pcoupl = no
gen-vel = no
"""


def write_g96(original, q, v, box, destination):
    lines = original.read_text().splitlines()
    begin = lines.index('POSITION')+1
    end = lines.index('END',begin)
    if (q.shape != (32512,3) or v.shape != q.shape or end-begin != len(q)
            or box.shape != (3,) or not all(np.isfinite(x).all() for x in (q,v,box))):
        raise ValueError('invalid phase-space shape or values')
    pos,vel = [],[]
    for i in range(len(q)):
        prefix = lines[begin+i][:24]
        pos.append(prefix+''.join(f'{x:15.9f}' for x in q[i]))
        vel.append(prefix+''.join(f'{x:15.9f}' for x in v[i]))
    output = lines[:begin]+pos+['END','VELOCITY']+vel+['END','BOX',
             ''.join(f'{x:15.9f}' for x in box),'END']
    with destination.open('x') as stream:
        stream.write('\n'.join(output)+'\n')


def run(command, directory, label, protocol, answer=None):
    env = dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',
               OPENBLAS_NUM_THREADS='1',GMX_MAXBACKUP='-1')
    def bound():
        n=protocol['resources']['address_limit_bytes']
        resource.setrlimit(resource.RLIMIT_AS,(n,n))
    start=time.monotonic()
    with (directory/f'{label}.stdout').open('x') as out,(directory/f'{label}.stderr').open('x') as err:
        process=subprocess.run([str(x) for x in command],cwd=directory,env=env,input=answer,text=True,
                               stdout=out,stderr=err,timeout=protocol['resources']['wall_limit_seconds_per_worker'],
                               preexec_fn=bound)
    phase2.write_json(directory/f'{label}-process.json',{'exit_code':process.returncode,'wall_seconds':time.monotonic()-start})
    if process.returncode:
        raise ValueError(f'{directory}/{label} exited {process.returncode}; see retained stderr')


def read_series(path, steps):
    table=np.loadtxt(path)
    if table.shape != (steps+1, 1+3*32512) or not np.isfinite(table).all():
        raise ValueError(f'invalid GROMACS trajectory series: {path}')
    expected=np.arange(steps+1)*.001
    if not np.allclose(table[:,0],expected,rtol=0,atol=1e-8):
        raise ValueError(f'GROMACS time series differs: {path}')
    return table[:,1:].reshape((steps+1,32512,3))


def g96_velocities(path):
    lines=path.read_text().splitlines()
    start=lines.index('VELOCITY')+1
    end=lines.index('END',start)
    values=np.asarray([[float(x) for x in row.split()[-3:]] for row in lines[start:end]])
    if values.shape!=(32512,3) or not np.isfinite(values).all():
        raise ValueError('invalid G96 velocities')
    return values


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path,required=True)
    parser.add_argument('--recover-first-native',type=Path)
    args=parser.parse_args()
    output,binary=args.output.resolve(),args.binary.resolve()
    protocol=phase2.load_json(PROTOCOL.read_text())
    rec_path=DATA/'reconstructed-v1/manifest.json'
    static_path=DATA/'gromacs-source-force-v1/manifest.json'
    for path,key in ((rec_path,'reconstruction_manifest_sha256'),(static_path,'static_gromacs_manifest_sha256'),
                     (SOURCE_TOPOLOGY,'source_topology_sha256'),(GMX,'gromacs_binary_sha256'),
                     (LIBRARY,'gromacs_library_sha256')):
        if phase2.sha(path)!=protocol[key]:
            raise ValueError(f'protocol input differs: {path}')
    rec,static=(phase2.load_json(x.read_text()) for x in (rec_path,static_path))
    if rec['status']!='reconstructed_geometry_screens_passed' or static['status']!='original_topology_force_checks_passed':
        raise ValueError('prior reference gates did not pass')
    if (protocol['timestep_fs']!=1 or protocol['steps']!=10 or
            protocol['comparison_steps']!=[0,1,5,10] or len(protocol['frames_ps'])!=len(protocol['seeds'])):
        raise ValueError('implemented trajectory settings differ')
    recovery=None
    if args.recover_first_native is not None:
        args.recover_first_native=args.recover_first_native.resolve()
        recovery=phase2.load_json(RECOVERY.read_text())
        if (recovery['schema_version']!=1 or recovery['recovered_time_ps']!=protocol['frames_ps'][0]
                or phase2.sha(PROTOCOL)!=recovery['original_protocol_sha256']
                or phase2.sha(binary)!=recovery['native_binary_sha256']):
            raise ValueError('recovery binary or protocol differs')
        prior_root=args.recover_first_native.parent.parent
        native_source_snapshot=prior_root/'sources'/recovery['native_source_sha256']/'phase2_popc_short_dynamics.rs'
        if not native_source_snapshot.is_file() or phase2.sha(native_source_snapshot)!=recovery['native_source_sha256']:
            raise ValueError('original native source snapshot differs')
        for path in (PROTOCOL,binary,AMBER_TOPOLOGY,
                     DATA/'reconstructed-v1'/str(protocol['frames_ps'][0])/'frame.inpcrd'):
            archived=prior_root/'sources'/phase2.sha(path)/path.name
            if not archived.is_file() or phase2.sha(archived)!=phase2.sha(path):
                raise ValueError(f'original native input snapshot differs: {path}')
        for name,digest in recovery['native_files_sha256'].items():
            if phase2.sha(args.recover_first_native/name)!=digest:
                raise ValueError(f'recovered native output differs: {name}')
        if phase2.load_json((args.recover_first_native/'native-process.json').read_text())['exit_code']!=0:
            raise ValueError('recovered native process did not complete')
        phase2.verify_history(args.recover_first_native/'constraints.jsonl',protocol['steps'])
    output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','scope':protocol['scope'],'cases':[]}
    try:
        files=[Path(__file__).resolve(),ROOT/'scripts/phase2.py',ROOT/'scripts/phase2_compare_reconstructed_popc.py',
               ROOT/'scripts/phase2_popc_reference_geometry_audit.py',ROOT/'examples/phase2_popc_short_dynamics.rs',
               ROOT/'Cargo.lock',PROTOCOL,rec_path,static_path,SOURCE_TOPOLOGY,AMBER_TOPOLOGY,HISTORY,binary,GMX,LIBRARY.resolve()]
        if recovery is not None:
            files.extend([RECOVERY,native_source_snapshot,
                          *[args.recover_first_native/name for name in recovery['native_files_sha256']]])
            report['recovered_native']={'time_ps':recovery['recovered_time_ps'],
                                        'original_directory':str(args.recover_first_native),
                                        'native_source_snapshot_sha256':recovery['native_source_sha256']}
        for t in protocol['frames_ps']:
            row=next(x for x in rec['cases'] if x['time_ps']==t)
            coord=DATA/'reconstructed-v1'/str(t)/'frame.inpcrd'
            if not row['passed'] or phase2.sha(coord)!=row['outputs']['frame.inpcrd']:
                raise ValueError('projected input differs from accepted reconstruction')
            files.extend([coord,DATA/f'frame-{t}ps.g96'])
        pins=phase2.snapshot_sources(files,output)
        report['input_sha256']=pins
        with HISTORY.open() as stream:
            header=phase2.load_json(next(stream))
        targets=np.asarray(header['targets'],dtype=float)
        if targets.shape!=(25856,3):
            raise ValueError('unexpected constraint target count')
        pairs,lengths=targets[:,:2].astype(int),targets[:,2]/10
        limits=protocol['comparison_limits']
        for t,seed in zip(protocol['frames_ps'],protocol['seeds']):
            case_dir=output/str(t)
            case_dir.mkdir()
            native_dir=case_dir/'native'
            native_dir.mkdir()
            if recovery is not None and t==recovery['recovered_time_ps']:
                for name in recovery['native_files_sha256']:
                    shutil.copyfile(args.recover_first_native/name,native_dir/name)
                    if phase2.sha(native_dir/name)!=recovery['native_files_sha256'][name]:
                        raise ValueError('recovered native copy differs')
            else:
                run([binary,AMBER_TOPOLOGY,DATA/'reconstructed-v1'/str(t)/'frame.inpcrd',native_dir,str(seed)],
                    native_dir,'native',protocol)
            geometry=phase2.verify_history(native_dir/'constraints.jsonl',protocol['steps'])
            initial=phase2.load_json((native_dir/'state-0.json').read_text())
            q,v,box=(np.asarray(initial[k],dtype=float) for k in ('positions_nm','velocities_nm_ps','box_nm'))
            gmx_dir=case_dir/'gromacs'
            gmx_dir.mkdir()
            g96=gmx_dir/'initial.g96'
            write_g96(DATA/f'frame-{t}ps.g96',q,v,box,g96)
            roundtrip,_,cell=frame(g96)
            if (np.max(np.abs(roundtrip-q))>1e-9 or np.max(np.abs(cell-box))>1e-9
                    or np.max(np.abs(g96_velocities(g96)-v))>1e-9):
                raise ValueError('GROMACS phase-space round trip differs')
            (gmx_dir/'settings.mdp').write_text(MDP)
            (gmx_dir/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
            run([GMX,'grompp','-f','settings.mdp','-c','initial.g96','-p',SOURCE_TOPOLOGY,
                 '-o','run.tpr','-po','processed.mdp','-pp','processed.top','-maxwarn','0'],gmx_dir,'grompp',protocol)
            run([GMX,'mdrun','-s','run.tpr','-deffnm','run','-ntmpi','1','-ntomp','1','-nb','cpu','-noconfout'],
                gmx_dir,'mdrun',protocol)
            run([GMX,'traj','-s','run.tpr','-f','run.trr','-ox','positions.xvg','-ov','velocities.xvg',
                 '-of','forces.xvg','-xvg','none','-fp'],gmx_dir,'traj',protocol,'0\n')
            qg,vg,fg=(read_series(gmx_dir/f'{field}.xvg',protocol['steps']) for field in ('positions','velocities','forces'))
            all_geometry=[]
            for positions in qg:
                delta=positions[pairs[:,0]]-positions[pairs[:,1]]
                delta-=box*np.rint(delta/box)
                all_geometry.append(float(np.max(np.abs(np.linalg.norm(delta,axis=1)/lengths-1))))
            checks=[]
            for step in protocol['comparison_steps']:
                data=phase2.load_json((native_dir/f'state-{step}.json').read_text())
                nq,nv,nf=(np.asarray(data[k],dtype=float) for k in ('positions_nm','velocities_nm_ps','forces_kj_mol_nm'))
                delta=nq-qg[step]
                delta-=box*np.rint(delta/box)
                force=comparison(nf,fg[step],limits['force_component_absolute_kj_mol_nm'],
                                 limits['force_component_relative'])
                row={'step':step,'position_max_abs_nm':float(np.max(np.abs(delta))),
                     'velocity_max_abs_nm_ps':float(np.max(np.abs(nv-vg[step]))),
                     'gromacs_max_relative_constraint_error':all_geometry[step],
                     'force_comparison_on_separate_trajectories':force}
                row['passed']=(row['position_max_abs_nm']<=limits['position_max_abs_nm']
                               and row['velocity_max_abs_nm_ps']<=limits['velocity_max_abs_nm_ps']
                               and force['components_above_limit']==0)
                checks.append(row)
            case={'time_ps':t,'seed':seed,'native_geometry':geometry,
                  'gromacs_max_relative_constraint_error':max(all_geometry),'checks':checks}
            case['passed']=(case['gromacs_max_relative_constraint_error']<=limits['constraint_relative']
                            and all(x['passed'] for x in checks))
            case['output_sha256']={str(p.relative_to(case_dir)):phase2.sha(p) for p in case_dir.rglob('*') if p.is_file()}
            report['cases'].append(case)
            phase2.write_json(case_dir/'result.json',case)
            print(json.dumps({'time_ps':t,'passed':case['passed'],'checks':checks}),flush=True)
        if any(phase2.sha(path)!=digest for path,digest in pins.items()):
            raise ValueError('comparison input changed')
        report['status']=('bounded_trajectory_screens_passed' if all(x['passed'] for x in report['cases'])
                          else 'bounded_trajectory_screens_unresolved')
    except Exception as error:
        report['failure']=str(error)
    phase2.write_json(output/'manifest.json',report)
    print(json.dumps({'status':report['status'],'failure':report.get('failure')}),flush=True)
    return int(report['status']=='failed')


if __name__=='__main__':
    raise SystemExit(main())
