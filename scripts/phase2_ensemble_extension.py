#!/usr/bin/env python3
"""Prospective longer ensemble cases with bounded parallel replica execution."""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import phase2
import phase2_ensemble as ensemble
from phase2_molecular_npt import capture_process

ROOT=phase2.ROOT
PROTOCOL=ensemble.PROTOCOL.with_name('longer-ensemble-protocol-v3.json')
FOLLOWUP=ensemble.PROTOCOL.with_name('ensemble-reference-resource-followup-v2.json')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path);parser.add_argument('--preflight-report',type=Path)
    parser.add_argument('--reference-worker',action='store_true');parser.add_argument('--settings',type=Path)
    parser.add_argument('--native-worker',action='store_true')
    args=parser.parse_args();args.fixture=args.fixture.resolve();args.output=args.output.resolve()
    protocol=phase2.load_json(PROTOCOL.read_text());followup=phase2.load_json(FOLLOWUP.read_text())
    if args.native_worker:
        resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,)*2)
        binary=args.binary.resolve()
        os.execv(str(binary),[str(binary),str(args.fixture/'tip3p.prmtop'),str(args.fixture/'tip3p.inpcrd'),str(args.settings.resolve()),str(args.output)])
    if args.reference_worker:
        resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,)*2)
        config=phase2.load_json(args.settings.read_text())
        print(json.dumps(ensemble.reference_run(args.fixture,config,args.output,followup),allow_nan=False));return 0
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'cases':[]}
    try:
        if args.binary is None or args.preflight_report is None:raise ValueError('binary and passing preflight required')
        args.binary=args.binary.resolve();preflight=phase2.load_json(args.preflight_report.read_text())
        if preflight['status']!='passed' or preflight['input_sha256'].get(str(args.binary))!=phase2.sha(args.binary):raise ValueError('preflight binary differs')
        parent=phase2.load_json(ensemble.PROTOCOL.read_text())
        allowed={'warmup_ps','analyzed_ps','sample_interval_ps','seed_triplets','capture_wall_limit_seconds','reference_wall_limit_seconds','scope','execution'}
        if any(protocol.get(k)!=v for k,v in parent.items() if k not in allowed):raise ValueError('extension changes frozen model/statistical criteria')
        if phase2.sha(args.fixture/'manifest.json')!=protocol['fixture_manifest_sha256']:raise ValueError('fixture identity differs')
        fixture=phase2.load_json((args.fixture/'manifest.json').read_text())
        for name,digest in fixture['output_sha256'].items():
            if phase2.sha(args.fixture/name)!=digest:raise ValueError('fixture bytes changed')
        files=[Path(__file__).resolve(),Path(ensemble.__file__).resolve(),Path(phase2.__file__).resolve(),PROTOCOL,FOLLOWUP,ensemble.PROTOCOL,
            args.binary,args.preflight_report.resolve(),ROOT/'examples/phase2_ensemble.rs',ROOT/'gumol-input/src/amber.rs',
            ROOT/'gumol-core/src/energy/global/pme.rs',ROOT/'gumol-core/src/energy/global/ewald.rs',ROOT/'gumol-gpu/src/coulomb.rs',
            ROOT/'gumol-sim/src/md/monte_carlo_barostat.rs',ROOT/'gumol-sim/src/md/molecular_dynamics.rs',
            ROOT/'scripts/phase2_molecular_npt.py',ROOT/'gumol-core/src/energy/global/mod.rs',ROOT/'gumol-gpu/src/lib.rs']
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,RAYON_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        jobs=[]
        for dt in protocol['timestep_fs']:
            for replica,seeds in enumerate(protocol['seed_triplets'],1):
                directory=args.output/f'{dt}fs-{replica}';directory.mkdir()
                config=ensemble.settings(protocol,dt,seeds,False);phase2.write_json(directory/'settings.json',config)
                jobs.append((dt,replica,directory,config))
        def execute(job,backend):
            dt,replica,directory,config=job;start=time.monotonic()
            if backend=='native':
                command=[sys.executable,str(Path(__file__).resolve()),'--fixture',str(args.fixture),'--output',str(directory),'--binary',str(args.binary),'--native-worker','--settings',str(directory/'settings.json')]
                label='capture';limit=protocol['capture_wall_limit_seconds']
            else:
                command=[sys.executable,str(Path(__file__).resolve()),'--fixture',str(args.fixture),'--output',str(directory),'--reference-worker','--settings',str(directory/'settings.json')]
                label='reference';limit=protocol['reference_wall_limit_seconds']
            with (directory/(label+'.stdout')).open('x') as out,(directory/(label+'.stderr')).open('x') as err:
                # Reference workers set their own address cap. Avoid preexec_fn
                # when spawning from these worker threads.
                code,rss=capture_process(command,out,err,env,limit,False,apply_cpu_address_limit=False)
            result={'exit_code':code,'wall_seconds':time.monotonic()-start,'peak_rss_kib':rss}
            phase2.write_json(directory/(label+'-process.json'),result)
            if code:raise ValueError(f'{dt}fs-{replica}/{backend} failed')
            print(json.dumps({'case':f'{dt}fs-{replica}','backend':backend,'status':'completed','seconds':result['wall_seconds']}),flush=True)
            return result
        # Separate pools keep one slow reference from idling the native queue.
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as native_pool,concurrent.futures.ThreadPoolExecutor(max_workers=3) as ref_pool:
            native=[native_pool.submit(execute,job,'native') for job in jobs]
            reference=[ref_pool.submit(execute,job,'reference') for job in jobs]
            for job,native_future,reference_future in zip(jobs,native,reference):
                dt,replica,directory,config=job
                case={'timestep_fs':dt,'replica':replica,'status':'failed'};report['cases'].append(case)
                case['native_process']=native_future.result();case['reference_process']=reference_future.result()
                capture=phase2.load_json((directory/'capture.json').read_text());total=config['warmup_steps']+config['sample_steps']
                if capture['completed_steps']!=total:raise ValueError('incomplete native trajectory')
                case['geometry_history']=phase2.verify_history(directory/'constraints.jsonl',total)
                if capture['device'] is not None:raise ValueError('CPU extension unexpectedly used a GPU provider')
                case['native_backend']='cpu';case['checkpoints']=ensemble.numerical_checks(args.fixture,capture['checkpoints'])
                if not case['checkpoints']['passed']:raise ValueError('independent force/energy checkpoint failed')
                case['reference']=phase2.load_json((directory/'reference.stdout').read_text())
                if case['reference']['sampled_geometry_error']>1e-4:raise ValueError('reference geometry failed')
                case['reference_checkpoints']=ensemble.numerical_checks(args.fixture,phase2.load_json((directory/'reference-checkpoints.json').read_text()))
                if not case['reference_checkpoints']['passed']:raise ValueError('reference dynamic force/energy checkpoint failed')
                case['statistics']=ensemble.analyze_case(directory,config);case['status']='completed'
                case['output_sha256']={p.name:phase2.sha(p) for p in directory.iterdir() if p.is_file()}
                phase2.write_json(directory/'result.json',case)
                phase2.write_json(args.output/f'progress-{dt}fs-{replica}.json',{'completed_cases':len(report['cases']),'case':f'{dt}fs-{replica}'})
        report['ensemble_assessment']=ensemble.compare_replicas(report['cases'])
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('source changed during extension')
        report['status']='completed_engineering_investigation'
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ['status','failure','ensemble_assessment']},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
