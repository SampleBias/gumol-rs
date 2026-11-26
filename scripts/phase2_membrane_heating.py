#!/usr/bin/env python3
"""Run bounded native NVT heating only after membrane reference checks pass."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2

ROOT=phase2.ROOT;BASE=ROOT/'dev_archive/generated/phase2-build'
PROTOCOL=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-heating-protocol-v1.json'


def check_temperature_window(capture, samples):
    """Check the last 500 integration steps against the sparse log and native decision."""
    version = capture["schema_version"]
    if type(version) is not int or version not in (1, 2):
        raise ValueError("unknown heating capture version")
    if any(type(r["step"]) is not int for r in samples) or [r["step"] for r in samples] != list(range(10, 2001, 10)):
        raise ValueError("missing or reordered ten-step heating samples")
    mean = phase2.number(capture["late_mean_temperature_k"], "late mean temperature")
    if not 0 < mean < 1000 or capture["temperature_screen_passed"] is not (abs(mean - 303.15) <= 5):
        raise ValueError("temperature decision differs")
    if version == 1:
        return {"source": "native_mean_only", "first_step": 1501, "last_step": 2000}
    window = capture.get("late_temperatures_k")
    if not isinstance(window, list) or len(window) != 500:
        raise ValueError("expected 500 late temperatures")
    if any(not 0 < phase2.number(t, "late temperature") < 1000 for t in window):
        raise ValueError("invalid late temperature")
    if window[9::10] != [r["temperature_k"] for r in samples[150:]]:
        raise ValueError("late temperatures differ from the ten-step log")
    recomputed = math.fsum(window) / len(window)
    if not math.isclose(recomputed, mean, rel_tol=1e-13):
        raise ValueError("late temperatures differ from the native mean")
    return {"source": "full_step_series", "first_step": 1501, "last_step": 2000,
            "recomputed_mean_k": recomputed}


def main():
    import numpy as np
    import phase2_geometry as geometry
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=['popc','walp'],required=True)
    parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--reference',type=Path,required=True)
    args=parser.parse_args()
    for name in ['binary','output','reference']:setattr(args,name,getattr(args,name).resolve())
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'kind':args.kind}
    try:
        protocol=phase2.load_json(PROTOCOL.read_text());reference=phase2.load_json(args.reference.read_text())
        if reference['kind']!=args.kind or reference['status']!='passed_conditional_trial_checks':raise ValueError('membrane reference/convergence checks have not passed')
        if args.kind=='walp':top=BASE/'walp-assembly-1/walp23-popc.prmtop';prep_path=BASE/'walp-refine-5/manifest.json'
        else:top=BASE/'full-popc-source/popc-pairs-normalized.prmtop';prep_path=BASE/'full-popc-continuous-9/manifest.json'
        prep=phase2.load_json(prep_path.read_text());coords=prep_path.parent/prep['measurements']['candidate_coordinates']
        if prep['status']!='constrained_minimization_screens_passed' or phase2.sha(coords)!=prep['measurements']['candidate_coordinates_sha256']:raise ValueError('preparation identity differs')
        if reference['input_sha256'].get(str(top))!=phase2.sha(top) or reference['input_sha256'].get(str(coords))!=phase2.sha(coords):raise ValueError('reference validated different membrane inputs')
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),Path(geometry.__file__).resolve(),PROTOCOL,args.binary,args.reference,top,coords,prep_path,
            ROOT/'examples/phase2_membrane_heating.rs',ROOT/'gumol-input/src/amber.rs',ROOT/'gumol-sim/src/md/molecular_dynamics.rs']
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        start=time.monotonic();timed_out=False
        with (args.output/'stdout').open('x') as out,(args.output/'stderr').open('x') as err:
            child=subprocess.Popen([str(args.binary),str(top),str(coords),str(args.output),'--gpu'],env=env,stdout=out,stderr=err)
            while True:
                pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                if pid:break
                if time.monotonic()-start>=protocol['wall_limit_seconds']:
                    timed_out=True;child.kill();_,status,usage=os.wait4(child.pid,0);break
                time.sleep(.2)
        child.returncode=os.waitstatus_to_exitcode(status)
        report.update(wall_seconds=time.monotonic()-start,peak_rss_kib=usage.ru_maxrss,exit_code=child.returncode,timed_out=timed_out)
        if child.returncode:raise ValueError('bounded heating failed; see retained stderr and geometry history')
        capture=phase2.load_json((args.output/'capture.json').read_text())
        if capture['completed_steps']!=2000 or capture['device']!={'pair':[2001,0,0],'coulomb':[2001,0,0]}:raise ValueError('incomplete heating or required GPU counters differ')
        report['geometry']=phase2.verify_history(args.output/'constraints.jsonl',2000)
        rows=[phase2.load_json(line) for line in (args.output/'samples.jsonl').read_text().splitlines()]
        report['temperature_window']=check_temperature_window(capture,rows)
        from openmm import app,unit
        topology=app.AmberPrmtopFile(str(top));system=topology.createSystem(removeCMMotion=False)
        masses=np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])
        bonds=[(a.index,b.index) for a,b in topology.topology.bonds()]
        contacts=[]
        for step in [1000,2000]:
            frame=phase2.load_json((args.output/f'state-{step}.json').read_text());q=np.asarray(frame['positions_nm']);box=np.asarray(frame['box_nm']);v=np.asarray(frame['velocities_nm_ps'])
            if q.shape!=(len(masses),3) or v.shape!=q.shape or not np.isfinite(v).all():raise ValueError('invalid heating geometry frame')
            _,owners=geometry.whole_molecules(q,box,bonds)
            contacts.append(geometry.heavy_contact_lower_bound(q,box,owners,masses))
        report.update(measurements=capture,contacts=contacts)
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('heating inputs changed')
        passed=capture['temperature_screen_passed'] and all(x['distance_nm']>=.2 for x in contacts)
        report['status']='passed_bounded_heating_checks' if passed else 'unresolved_temperature_or_contacts'
        report['limitation']='Initial NVT heating and short temperature relaxation only; not structural equilibration, NPT acceptance, physical benchmark or restart validation.'
        report['output_sha256']={p.name:phase2.sha(p) for p in args.output.iterdir() if p.is_file()}
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ['status','failure','wall_seconds','measurements','contacts']},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
