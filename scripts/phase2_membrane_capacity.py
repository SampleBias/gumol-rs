#!/usr/bin/env python3
"""Measure bounded CPU/required-GPU capacity with preparation gates."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import threading
import time

import phase2
from phase2_molecular_npt import capture_process

ROOT=phase2.ROOT
PROTOCOL=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-protocol-v1.json'


def validate_capture(capture, steps):
    import numpy as np
    atoms=phase2.integer(capture['atoms'],'capacity atom count')
    if atoms not in (32512,30976) or capture['schema_version']!=1 or capture['status']!='capacity_measurement_only':
        raise ValueError('unsupported capacity capture')
    if phase2.integer(capture['steps'],'capacity steps')!=steps:raise ValueError('incomplete capacity steps')
    for key in ('positions_nm','forces_kj_mol_nm'):
        values=np.asarray(capture[key],dtype=float)
        if values.shape!=(atoms,3) or not np.isfinite(values).all():raise ValueError('invalid captured '+key)
    box=np.asarray(capture['box_nm'],dtype=float)
    if box.shape!=(3,) or not np.isfinite(box).all() or min(box)<=0:raise ValueError('invalid captured cell')
    if not np.isfinite(float(capture['energy_kj_mol'])):raise ValueError('invalid captured energy')
    for key,count in (('force_seconds',5),('step_seconds',steps)):
        values=np.asarray(capture[key],dtype=float)
        if values.shape!=(count,) or not np.isfinite(values).all() or np.any(values<=0):raise ValueError('invalid captured timings')


def monitor_gpu(stop, measurement):
    """Device-wide usage includes desktop and other applications, not just us."""
    while not stop.is_set():
        try:
            if 'device_identity' not in measurement:
                identity=subprocess.run(['nvidia-smi','--query-gpu=name,driver_version,memory.total','--format=csv,noheader'],capture_output=True,text=True,timeout=3)
                if identity.returncode:raise ValueError(identity.stderr.strip())
                measurement['device_identity']=identity.stdout.strip()
            child=subprocess.run(['nvidia-smi','--query-gpu=memory.used','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=3)
            if child.returncode:raise ValueError(child.stderr.strip())
            values=[int(line.strip()) for line in child.stdout.splitlines()]
            if len(values)!=1:raise ValueError('memory sampling expects one physical GPU')
            measurement.setdefault('baseline_mib',values[0])
            measurement['peak_device_used_mib']=max(measurement.get('peak_device_used_mib',0),values[0])
            measurement['samples']=measurement.get('samples',0)+1
        except Exception as error:measurement['unavailable_or_interrupted']=str(error)
        stop.wait(.5)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('topology','coordinates','output','binary'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--preparation',type=Path)
    parser.add_argument('--backend',choices=('both','cpu'),default='both')
    parser.add_argument('--steps',type=int,choices=(10,100),help='Explicit prepared-system measurement length; default 10')
    parser.add_argument('--resource-followup',type=Path,help='Versioned 100-step resource follow-up protocol')
    parser.add_argument('--host-load-note',required=True)
    args=parser.parse_args()
    for name in ('topology','coordinates','output','binary'):setattr(args,name,getattr(args,name).resolve())
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'host_load_note':args.host_load_note,'backends':{}}
    try:
        import numpy as np
        protocol=phase2.load_json(PROTOCOL.read_text());steps=0
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),ROOT/'scripts/phase2_molecular_npt.py',
            PROTOCOL,args.topology,args.coordinates,args.binary,ROOT/'examples/phase2_membrane_capacity.rs',
            ROOT/'gumol-input/src/amber.rs',ROOT/'gumol-core/src/energy/global/pme.rs',
            ROOT/'gumol-core/src/energy/global/ewald.rs',ROOT/'gumol-core/src/energy/global/mod.rs',
            ROOT/'gumol-gpu/src/coulomb.rs']
        if args.backend=='cpu':files.append(PROTOCOL.with_name('membrane-cpu-capacity-followup-v1.json'))
        if args.preparation is None and (args.steps is not None or args.resource_followup is not None):raise ValueError('step override requires an accepted preparation')
        if args.preparation is not None:
            prep_path=args.preparation.resolve();prep=phase2.load_json(prep_path.read_text())
            if prep['status']!='constrained_minimization_screens_passed':raise ValueError('preparation screens have not passed')
            measurements=prep['measurements']
            if measurements['candidate_coordinates_sha256']!=phase2.sha(args.coordinates):raise ValueError('coordinates differ from accepted geometry checkpoint')
            if prep['input_sha256'].get(str(args.topology))!=phase2.sha(args.topology):raise ValueError('preparation topology differs')
            steps=args.steps if args.steps is not None else protocol['steps_after_passed_preparation_only'];files.append(prep_path)
            if steps==100:
                followup=PROTOCOL.with_name('membrane-capacity-100-step-protocol-v1.json')
                if phase2.load_json(followup.read_text())['steps']!=100:raise ValueError('100-step protocol differs')
                files.append(followup)
        resource_followup=None
        if args.resource_followup is not None:
            resource_path=args.resource_followup.resolve();resource_followup=phase2.load_json(resource_path.read_text())
            previous=ROOT/'dev_archive/generated/phase2-hf-capacity-100-20261110/output/capacity/manifest.json'
            if (steps!=100 or args.backend!='both' or resource_followup.get('steps')!=100 or
                resource_followup.get('cpu_address_space_limit_bytes')!=4*1024**3 or
                resource_followup.get('wall_limit_seconds_per_backend')!=1200 or
                resource_followup.get('backend_order')!=['gpu','cpu'] or
                phase2.sha(previous)!=resource_followup['prior_failure_manifest_sha256']):
                raise ValueError('resource follow-up differs from the frozen 100-step protocol or prior failure')
            prior=phase2.load_json(previous.read_text())
            if prior['status']!='failed' or prior['backends']['cpu']['exit_code']!=-6:
                raise ValueError('prior memory-allocation failure differs')
            prlimit=shutil.which('prlimit')
            if not prlimit:raise ValueError('resource follow-up requires prlimit')
            files.extend([resource_path,previous,Path(prlimit).resolve()])
            report['resource_followup']={'protocol_sha256':phase2.sha(resource_path),
                'prior_failure_manifest_sha256':phase2.sha(previous),'cpu_address_space_limit_bytes':4*1024**3,
                'wall_limit_seconds_per_backend':1200,'backend_order':['gpu','cpu']}
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,RAYON_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        captures={}
        selected=(('gpu','cpu') if resource_followup is not None else ('cpu','gpu')) if args.backend=='both' else ('cpu',)
        report['selected_backends']=list(selected)
        for backend in selected:
            path=args.output/backend;path.mkdir()
            command=[str(args.binary),str(args.topology),str(args.coordinates),str(path),str(steps)]
            if backend=='gpu':command.append('--gpu')
            elif resource_followup is not None:command=[prlimit,'--as=4294967296','--',*command]
            start=time.monotonic()
            gpu_memory={'scope':'Device-wide memory used, including desktop/other applications; not exclusive child VRAM'}
            stop=threading.Event();monitor=None
            if backend=='gpu':
                monitor=threading.Thread(target=monitor_gpu,args=(stop,gpu_memory));monitor.start()
            try:
                with (path/'capture.stdout').open('x') as out,(path/'capture.stderr').open('x') as err:
                    limit=resource_followup['wall_limit_seconds_per_backend'] if resource_followup else protocol['wall_limit_seconds_per_backend']
                    code,rss=capture_process(command,out,err,env,limit,backend=='gpu',apply_cpu_address_limit=resource_followup is None)
            finally:
                stop.set()
                if monitor is not None:monitor.join()
            record={'exit_code':code,'wall_seconds':time.monotonic()-start,'peak_rss_kib':rss}
            if backend=='gpu':record['gpu_memory']=gpu_memory
            report['backends'][backend]=record
            if code:raise ValueError(f'{backend} capacity worker failed; retained stderr')
            capture=phase2.load_json((path/'capture.json').read_text());captures[backend]=capture
            validate_capture(capture,steps)
            if backend=='gpu':
                expected=7+(1+steps if steps else 0)
                if capture['device']!={'pair':[expected,0,0],'coulomb':[expected,0,0]}:raise ValueError('required-device counters differ')
                record['device']=capture['device']
            record.update(atoms=capture['atoms'],steps=steps,import_seconds=capture['import_seconds'],
                first_force_seconds=capture['first_force_seconds'],force_seconds=capture['force_seconds'],step_seconds=capture['step_seconds'])
            if steps:
                record['geometry_history']=phase2.verify_history(path/'constraints.jsonl',steps)
                row_bytes=sum(len(line.encode()) for line in (path/'constraints.jsonl').read_text().splitlines(keepends=True)[1:-1])/steps
                seconds=float(np.mean(capture['step_seconds']))
                record['illustrative_250_ns_projection']={'step_seconds_mean':seconds,'ns_per_day':.0864/seconds,
                    'days_without_equilibration':250*seconds/.0864,'audit_bytes_per_step':row_bytes,
                    'audit_bytes_at_1fs':round(250_000_000*row_bytes),
                    'float64_position_bytes_at_10ps':capture['atoms']*3*8*25000,
                    'limits':f'{steps} fixed-cell steps only; no barostat or trajectory I/O. Host contention and long-run effects are not modeled; this is not an approved allocation.'}
            record['output_sha256']={p.name:phase2.sha(p) for p in path.iterdir() if p.is_file()}
        if args.backend=='both':
            a,b=captures['gpu'],captures['cpu']
            if a['atoms']!=b['atoms']:raise ValueError('backend atom counts differ')
            af,bf=np.asarray(a['forces_kj_mol_nm']),np.asarray(b['forces_kj_mol_nm'])
            if af.shape!=(a['atoms'],3) or bf.shape!=af.shape or not np.isfinite(af).all() or not np.isfinite(bf).all():raise ValueError('invalid force capture')
            force_errors=np.abs(af-bf);failures=int(np.sum(force_errors>.01+1e-4*np.abs(bf)))
            energy_error=abs(a['energy_kj_mol']-b['energy_kj_mol']);energy_limit=.01+1e-5*abs(b['energy_kj_mol'])
            report['backend_consistency']={'force_failures':failures,'maximum_force_error':float(np.max(force_errors)),
                'energy_error':energy_error,'energy_limit':energy_limit}
            if failures or not np.isfinite(energy_error) or energy_error>energy_limit:raise ValueError('backend consistency failed')
        else:report['backend_consistency']={'status':'not_assessed','reason':'Explicit CPU-only follow-up'}
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('input changed during measurement')
        report['status']='bounded_capacity_measured'
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ('status','failure','backends')},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
