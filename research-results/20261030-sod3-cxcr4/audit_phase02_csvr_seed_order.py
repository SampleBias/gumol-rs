#!/usr/bin/env python3
"""Post-hoc seed-order diagnostics from hash-verified targeted run artifacts."""
import argparse
import json
from pathlib import Path
import re
import traceback

import numpy as np
import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_csvr_targeted as targeted
import validate_phase02_csvr_replication as replication

ROOT=targeted.ROOT
GATE=targeted.GATE
RECORDS=[('targeted',GATE/'csvr-multiseed-targeted-reference.json',512),('replication',GATE/'csvr-multiseed-replication-reference.json',2048)]


def moments(x):
    x=np.asarray(x,dtype=float)
    if x.ndim!=1 or len(x)<64 or not np.isfinite(x).all() or np.std(x,ddof=1)<=0:raise ValueError('invalid or degenerate seed series')
    return {'mean':float(np.mean(x)),'sample_sd':float(np.std(x,ddof=1)),'lag1_correlation':float(np.corrcoef(x[:-1],x[1:])[0,1]),'block_means':[float(np.mean(a)) for a in x.reshape(-1,64)]}


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    unit_file=ROOT/'gumol-core/src/units.rs';const_file=ROOT/'gumol-core/src/consts.rs'
    mass_match=re.search(r'const U_IN_KG: f64 = ([0-9.eE+-]+);',unit_file.read_text())
    avogadro_match=re.search(r'pub const AVOGADRO_NUMBER: f64 = ([0-9.eE+-]+);',const_file.read_text())
    if not mass_match or not avogadro_match:raise ValueError('Gumol unit constants unavailable')
    gumol_unit=float(mass_match.group(1))*float(avogadro_match.group(1))*1000
    if not np.isfinite(gumol_unit) or not .999<gumol_unit<1.001:raise ValueError('unexpected Gumol kinetic energy conversion')
    files=[Path(__file__).resolve(),Path(phase.__file__).resolve(),Path(targeted.__file__).resolve(),Path(replication.__file__).resolve(),unit_file,const_file,*[x[1] for x in RECORDS]]
    pins={str(f.relative_to(ROOT)):bonded.sha(f) for f in files};report={'schema_version':1,'status':'incomplete','input_sha256':pins,'failure':None,'studies':{},'limitations':'Post-hoc descriptive seed-order analysis; lag correlations do not prove independence or explain a discrepancy.'}
    try:
        for label,path,n in RECORDS:
            rec=json.loads(path.read_text())
            if rec['status']!='completed':raise ValueError('incomplete input record')
            base=Path(rec['artifact_directory']);prefix='original/' if label=='targeted' else ''
            g=[];r=[];energy_error={'gumol':0.,'gromacs':0.}
            for i in range(n):
                stem=f'{prefix}{i:04d}/';gp=base/(stem+'command-01.log');rp=base/(stem+'reference-velocity.xvg');kp=base/(stem+'reference-kinetic.xvg')
                if bonded.sha(gp)!=rec['artifact_sha256'][stem+'command-01.log'] or bonded.sha(rp)!=rec['artifact_sha256'][stem+'reference-velocity.xvg'] or bonded.sha(kp)!=rec['artifact_sha256'][stem+'reference-kinetic.xvg']:
                    raise ValueError('artifact hash mismatch: '+stem)
                obj=json.JSONDecoder().raw_decode(gp.read_text())[0];all_gv=np.asarray([f['velocities_nm_ps'] for f in obj['frames']],dtype=float)
                all_rv=np.asarray(phase.rows(rp,3,13),dtype=float)[:,1:].reshape(3,4,3);gv=all_gv[2];rv=all_rv[2]
                if gv.shape!=(4,3) or not np.isfinite(gv).all() or not np.isfinite(rv).all():raise ValueError('invalid velocity artifact')
                masses=np.array([12.,1.,12.,1.]);gkin=np.array([f['kinetic_kj_mol'] for f in obj['frames']]);rkin=np.asarray(phase.rows(kp,3,2))[:,1]
                for engine,vel,observed in (('gumol',all_gv,gkin),('gromacs',all_rv,rkin)):
                    computed=.5*np.einsum('a,tai,tai->t',masses,vel,vel)*(gumol_unit if engine=='gumol' else 1.)
                    err=float(np.max(np.abs(computed-observed)))
                    if not np.isfinite(err) or err>1e-8:raise ValueError('sample velocity/kinetic energy mismatch')
                    energy_error[engine]=max(energy_error[engine],err)
                g.append([gv[a,b] for _,a,b in targeted.TARGETS]);r.append([rv[a,b] for _,a,b in targeted.TARGETS])
            g=np.asarray(g);r=np.asarray(r);source=rec['datasets']['original']['targeted_intervals'] if label=='targeted' else rec['targeted_intervals'];metrics={}
            for j,(name,_,_) in enumerate(targeted.TARGETS):
                gm,rm=moments(g[:,j]),moments(r[:,j]);stored=source['endpoints'][j]
                if abs(gm['mean']-stored['gumol_mean_nm_ps'])>1e-12 or abs(rm['mean']-stored['gromacs_mean_nm_ps'])>1e-12:raise ValueError('summary differs from raw artifact means')
                metrics[name]={'gumol':gm,'gromacs':rm,'same_index_cross_correlation':float(np.corrcoef(g[:,j],r[:,j])[0,1])}
            report['studies'][label]={'samples_per_engine':n,'metrics':metrics,'gumol_kinetic_unit_factor':gumol_unit,'max_velocity_kinetic_error_kj_mol':energy_error}
        if any(bonded.sha(ROOT/p)!=h for p,h in pins.items()):raise ValueError('input changed during analysis')
        report['status']='completed'
    except Exception as e:report['failure']={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'],report['failure'])
    if report['status']!='completed':raise SystemExit(1)


if __name__=='__main__':main()
