#!/usr/bin/env python3
"""Tighten optimizer convergence from a closed, audited membrane checkpoint."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import phase2
import phase2_geometry
import phase2_membranes as preparation

REFINEMENT=preparation.PROTOCOL.with_name('membrane-force-refinement-v1.json')


def verify_checkpoint(prior, stage, topology):
    manifest=phase2.load_json((prior/'manifest.json').read_text())
    if manifest.get('status') not in ('minimization_unresolved','failed'):raise ValueError('refinement needs a closed unresolved preparation attempt')
    if manifest['input_sha256'].get(str(topology))!=phase2.sha(topology):raise ValueError('refinement topology differs')
    record=phase2.load_json((prior/f'stage-{stage}.json').read_text())
    checkpoint=prior/f'stage-{stage}.inpcrd'
    if phase2.sha(checkpoint)!=record['coordinate_sha256']:raise ValueError('resume coordinate bytes changed')
    if record['restraint_k']!=0 or record['constraint_error']>1e-4 or record['serialized_constraint_error']>1e-4 or record['contact']['distance_nm']<.2:
        raise ValueError('resume requires an unrestrained checkpoint with passing geometry and contacts')
    return manifest,checkpoint


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('prior','topology','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--stage',type=int,required=True);parser.add_argument('--worker',action='store_true')
    parser.add_argument('--optimizer-followup',action='store_true')
    parser.add_argument('--continuous-optimizer',action='store_true')
    args=parser.parse_args()
    for name in ('prior','topology','output'):setattr(args,name,getattr(args,name).resolve())
    manifest,checkpoint=verify_checkpoint(args.prior,args.stage,args.topology)
    protocol=phase2.load_json(preparation.PROTOCOL.read_text());refinement=phase2.load_json(REFINEMENT.read_text())
    optimizer_path=preparation.PROTOCOL.with_name('membrane-optimizer-followup-v1.json')
    if args.continuous_optimizer:optimizer_path=preparation.PROTOCOL.with_name('membrane-continuous-optimizer-followup-v1.json')
    if args.optimizer_followup or args.continuous_optimizer:
        refinement=phase2.load_json(optimizer_path.read_text())
        protocol['optimizer_constraint_tolerance']=refinement['optimizer_constraint_tolerance']
        protocol['coordinate_projection_tolerance']=refinement['coordinate_projection_tolerance']
    if args.continuous_optimizer:protocol['continuous_optimizer']=True
    followup=preparation.PROTOCOL.with_name('membrane-pme-resource-followup-v1.json')
    protocol['ewald_accuracy']=phase2.load_json(followup.read_text())['preparation_ewald_accuracy']
    protocol['minimization_iteration_schedule']=refinement['iteration_schedule']
    protocol['minimization_tolerance_kj_mol_nm']=refinement['optimizer_tolerance_kj_mol_nm']
    for kind in ('popc','walp'):protocol[kind+'_restraint_k_kj_mol_nm2']=refinement['restraint_schedule_kj_mol_nm2']
    args.kind=manifest['kind'];args.coordinates=checkpoint;args.coarse_minimizer=True
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS,(protocol['address_space_limit_bytes'],)*2)
        print(json.dumps(preparation.minimize(args,protocol),allow_nan=False));return 0
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'kind':args.kind,'resume_attempt':str(args.prior),'resume_stage':args.stage}
    try:
        report['reference_versions']=phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),Path(preparation.__file__).resolve(),Path(phase2_geometry.__file__).resolve(),
            preparation.PROTOCOL,REFINEMENT,followup,preparation.PROTOCOL.with_name('membrane-minimizer-resource-followup-v1.json'),
            args.prior/'manifest.json',args.prior/f'stage-{args.stage}.json',checkpoint,args.topology,
            preparation.RESEARCH/'rigid_water_constraints.py']
        if args.optimizer_followup or args.continuous_optimizer:files.append(optimizer_path)
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        command=[sys.executable,str(Path(__file__).resolve()),'--prior',str(args.prior),'--stage',str(args.stage),
            '--topology',str(args.topology),'--output',str(args.output),'--worker']
        if args.optimizer_followup:command.append('--optimizer-followup')
        if args.continuous_optimizer:command.append('--continuous-optimizer')
        start=time.monotonic();timed_out=False
        with (args.output/'worker.stdout').open('x') as out,(args.output/'worker.stderr').open('x') as err:
            child=subprocess.Popen(command,stdout=out,stderr=err,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
            while True:
                pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                if pid:break
                if time.monotonic()-start>=protocol['minimization_wall_limit_seconds']:
                    timed_out=True;child.kill();_,status,usage=os.wait4(child.pid,0);break
                time.sleep(.1)
        child.returncode=os.waitstatus_to_exitcode(status)
        report.update(wall_seconds=time.monotonic()-start,peak_rss_kib=usage.ru_maxrss,exit_code=child.returncode,timed_out=timed_out)
        if child.returncode:raise ValueError('bounded refinement worker failed; see retained stderr/stages')
        report['measurements']=phase2.load_json((args.output/'worker.stdout').read_text())
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('refinement input changed')
        report['output_sha256']={p.name:phase2.sha(p) for p in args.output.iterdir() if p.is_file()}
        report['status']=report['measurements']['status']
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ('status','failure','wall_seconds','peak_rss_kib')},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
