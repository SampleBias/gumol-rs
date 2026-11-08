#!/usr/bin/env python3
"""Check that the patched factorial positive arm reproduces the normal prototype."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_sync_barostat as fixture
import validate_phase02_barostat_factorial as factorial

ROOT, GATE = bonded.ROOT, factorial.GATE
RECORD = GATE/'barostat-factorial-reference.json'
LIMITS = {'positions_nm':1e-10,'velocities_nm_ps':1e-9,'forces_kj_mol_nm':1e-9,'box_nm':1e-10,'pressure_bar':1e-8,'position_virial_kj_mol':1e-8,'applied_scale':1e-12}


def compare(original, recorded, dt):
    if original.get('schema_version')!=1 or original.get('dt_fs')!=dt or len(original.get('frames',[]))!=101 or len(recorded.get('frames',[]))!=11:
        raise ValueError('invalid output identity')
    maxima={k:0.0 for k in LIMITS}
    for index in range(11):
        a,b=original['frames'][index],recorded['frames'][index]
        if a['step']!=index or b['step']!=index or not math.isfinite(a['time_ps']) or abs(a['time_ps']-index*dt/1000)>1e-10 or abs(b['time_ps']-index*dt/1000)>1e-10:
            raise ValueError('invalid output time')
        for key in LIMITS:
            x,y=np.asarray(a[key],dtype=float),np.asarray(b[key],dtype=float)
            if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
                raise ValueError('invalid '+key)
            maxima[key]=max(maxima[key],float(np.max(np.abs(x-y))))
    return {'max_error':maxima,'limits':LIMITS,'status':'passed' if all(maxima[k]<=v for k,v in LIMITS.items()) else 'failed'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--gumol',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();binary=args.gumol.resolve(strict=True)
    files=[Path(__file__).resolve(),RECORD,fixture.GRO,ROOT/'examples/phase2_synchronized_long_water.rs',ROOT/'gumol-sim/src/md/synchronized_experimental.rs']
    pins={str(x.relative_to(ROOT)):bonded.sha(x) for x in files}; binary_hash=bonded.sha(binary)
    report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'binary_sha256':binary_hash,'commands':[],'cases':[],'limitations':'Post-hoc positive-arm cross-check of the same reused synthetic fixture; no independent validation.'}
    env={k:v for k,v in os.environ.items() if not k.startswith('LD_')};env.update(OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    try:
        data=json.loads(RECORD.read_text())
        if data['status']!='passed' or len(data['cases'])!=2:
            raise ValueError('factorial record incomplete')
        for case in data['cases']:
            dt=case['dt_fs'];cmd=[str(binary),str(fixture.GRO),str(dt)];report['commands'].append(cmd)
            p=subprocess.run(cmd,env=env,text=True,capture_output=True,check=True,timeout=120)
            result=compare(json.loads(p.stdout),case['arms']['on_late'],dt)
            report['cases'].append({'dt_fs':dt,'result':result})
        if any(bonded.sha(ROOT/p)!=h for p,h in pins.items()) or bonded.sha(binary)!=binary_hash:
            raise ValueError('input changed during cross-check')
        report['status']='passed' if all(c['result']['status']=='passed' for c in report['cases']) else 'failed'
    except Exception as e:
        report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
