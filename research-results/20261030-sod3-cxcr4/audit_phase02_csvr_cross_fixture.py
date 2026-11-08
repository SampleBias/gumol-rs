#!/usr/bin/env python3
"""Post-hoc association of shared seed labels across two different fixtures."""
import argparse
import json
from pathlib import Path
import re
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_csvr_seed_batches as batches
import validate_phase02_csvr_targeted as targeted
import validate_phase02_csvr_replication as replication

ROOT,GATE=targeted.ROOT,targeted.GATE
ANALYTIC=GATE/'csvr-seed-batches-reference.json'
PREVIOUS={'historical_512':GATE/'csvr-multiseed-targeted-reference.json','historical_2048':GATE/'csvr-multiseed-replication-reference.json'}


def corr(a,b):
    x,y=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    if x.shape!=y.shape or x.ndim!=1 or len(x)<2 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.std(x)==0 or np.std(y)==0:raise ValueError('invalid correlation series')
    return float(np.corrcoef(x,y)[0,1])


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    paths=[Path(__file__).resolve(),Path(phase.__file__).resolve(),Path(batches.__file__).resolve(),Path(targeted.__file__).resolve(),Path(replication.__file__).resolve(),ANALYTIC,*PREVIOUS.values()]
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in paths};report={'schema_version':1,'status':'incomplete','failure':None,'input_sha256':pins,'batches':{},'limitations':'Post-hoc within-engine, same-seed association between two different fixtures; not a causal decomposition or proof of independent streams.'}
    try:
        analytic=json.loads(ANALYTIC.read_text())
        if analytic['status']!='completed':raise ValueError('incomplete analytical study')
        base=Path(analytic['artifact_directory']);manifest=base/analytic['artifact_manifest']['relative_path']
        if bonded.sha(manifest)!=analytic['artifact_manifest']['sha256']:raise ValueError('analytical artifact manifest mismatch')
        hashes={}
        for line in manifest.read_text().splitlines():
            digest,path=line.split('  ',1)
            if path in hashes:raise ValueError('duplicate manifest entry')
            hashes[path]=digest
        if len(hashes)!=analytic['artifact_manifest']['entries']:raise ValueError('incomplete analytical manifest')
        for batch,record_path in PREVIOUS.items():
            previous=json.loads(record_path.read_text())
            if previous['status']!='completed':raise ValueError('incomplete prior study')
            prior_base=Path(previous['artifact_directory']);prefix='original/' if batch=='historical_512' else ''
            n=512 if batch=='historical_512' else 2048;glog=base/batch/'gumol.log';gkey=batch+'/gumol.log'
            if bonded.sha(glog)!=hashes[gkey]:raise ValueError('analytical Gumol log hash differs')
            gdata=json.JSONDecoder().raw_decode(glog.read_text())[0]
            if len(gdata['draws'])!=n:raise ValueError('wrong analytical seed count')
            expected_gstart=10001 if n==512 else 50001;expected_rstart=20001 if n==512 else 60001
            g_control=[];g_interact=[];r_control=[];r_interact=[];gvel=[];rvel=[]
            thermal=analytic['batches'][batch]['gumol_thermal_energy_kj_mol']
            for i,draw in enumerate(gdata['draws']):
                if draw['seed']!=expected_gstart+i:raise ValueError('Gumol seed mismatch')
                current=base/batch/f'{i:04d}'/'kinetic.xvg';ckey=f'{batch}/{i:04d}/kinetic.xvg';current_mdp=base/batch/f'{i:04d}'/'processed.mdp';cmkey=f'{batch}/{i:04d}/processed.mdp'
                stem=f'{prefix}{i:04d}/';oldg=prior_base/stem/'command-01.log';oldv=prior_base/stem/'reference-velocity.xvg';oldk=prior_base/stem/'reference-kinetic.xvg'
                old_mdp=prior_base/stem/'reference-processed.mdp'
                for path,key,source in ((current,ckey,hashes),(current_mdp,cmkey,hashes),(oldg,stem+'command-01.log',previous['artifact_sha256']),(oldv,stem+'reference-velocity.xvg',previous['artifact_sha256']),(oldk,stem+'reference-kinetic.xvg',previous['artifact_sha256']),(old_mdp,stem+'reference-processed.mdp',previous['artifact_sha256'])):
                    if bonded.sha(path)!=source[key]:raise ValueError('artifact hash mismatch: '+str(path))
                pattern=r'(?mi)^ld-seed\s*=\s*'+str(expected_rstart+i)+r'\s*$'
                if len(re.findall(pattern,current_mdp.read_text()))!=1 or len(re.findall(pattern,old_mdp.read_text()))!=1:raise ValueError('GROMACS seed mismatch')
                obj=json.JSONDecoder().raw_decode(oldg.read_text())[0]
                if obj['seed']!=expected_gstart+i:raise ValueError('prior Gumol seed mismatch')
                oldvel=np.asarray(obj['frames'][2]['velocities_nm_ps'],dtype=float)
                refvel=np.asarray(phase.rows(oldv,3,13))[2,1:].reshape(4,3)
                ref_energy=np.asarray(phase.rows(oldk,3,2))[2,1]/batches.GROMACS_KBT
                control_energy=np.asarray(phase.rows(current,101,2))[100,1]/batches.GROMACS_KBT
                g_control.append(draw['energy_kbt'][2]);g_interact.append(obj['frames'][2]['kinetic_kj_mol']/thermal)
                r_control.append(control_energy);r_interact.append(ref_energy)
                gvel.append([oldvel[a,b] for _,a,b in targeted.TARGETS]);rvel.append([refvel[a,b] for _,a,b in targeted.TARGETS])
            result={}
            for engine,control,interacting,vel in [('gumol',g_control,g_interact,gvel),('gromacs',r_control,r_interact,rvel)]:
                control=np.asarray(control);interacting=np.asarray(interacting);vel=np.asarray(vel)
                if vel.shape!=(n,3) or not np.isfinite(vel).all():raise ValueError('invalid prior velocities')
                result[engine]={'control_mean_energy_kbt':float(np.mean(control)),'interacting_mean_energy_kbt':float(np.mean(interacting)),
                                'control_vs_interacting_energy_correlation':corr(control,interacting),
                                'control_energy_vs_interacting_velocity_correlation':{name:corr(control,vel[:,j]) for j,(name,_,_) in enumerate(targeted.TARGETS)}}
            report['batches'][batch]={'n':n,'engines':result}
        if any(bonded.sha(ROOT/k)!=h for k,h in pins.items()):raise ValueError('audit inputs changed')
        report['status']='completed'
    except Exception as e:report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    if report['status']!='completed':raise SystemExit(1)


if __name__=='__main__':main()
