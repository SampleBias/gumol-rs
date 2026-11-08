#!/usr/bin/env python3
"""Descriptive, post-hoc offset audit of the earlier failed barostat comparison."""
import hashlib
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
INPUT=BASE/'barostat-time-sync-reference.json'
PROTOCOL=GATE/'LEGACY_BAROSTAT_ALIGNMENT_AUDIT.md'


def finite_vector(value,n):
    if not isinstance(value,list) or len(value)!=n or any(type(v) not in (int,float) or not math.isfinite(v) for v in value):
        raise ValueError('invalid recorded vector')
    return value


def analyze(data):
    if data.get('status')!='failed' or data.get('result',{}).get('status')!='failed':
        raise ValueError('expected the original failed comparison')
    cases=data['result'].get('cases')
    expected={(1.,'isotropic'),(1.,'semi_isotropic'),(2.,'isotropic'),(2.,'semi_isotropic')}
    if not isinstance(cases,list) or len(cases)!=len(expected):
        raise ValueError('unexpected comparison matrix')
    results=[]; seen=set()
    for case in cases:
        key=(case.get('dt_fs'),case.get('mode'))
        if key not in expected or key in seen:
            raise ValueError('unexpected or duplicate case')
        seen.add(key)
        gumol=case['gumol']['frames']; reference=case['gromacs']
        if len(gumol)!=4 or len(reference)!=4:
            raise ValueError('unexpected frame count')
        for frames in (gumol,reference):
            for i,frame in enumerate(frames):
                if frame['step']!=i or not math.isfinite(frame['time_ps']) or abs(frame['time_ps']-i*key[0]/1000.)>1e-10:
                    raise ValueError('incorrect frame schedule')
                finite_vector(frame['cell_a'],3)
                if any(v<=0 for v in frame['cell_a']):
                    raise ValueError('invalid cell')
                if len(frame['positions_a'])!=2:
                    raise ValueError('invalid position count')
                for vector in frame['positions_a']:
                    finite_vector(vector,3)
                if not math.isfinite(frame['pressure_bar']):
                    raise ValueError('invalid pressure')
        trace=gumol[1]['trace']
        applied=trace['applied_scale']; pending=trace['next_scale']
        if len(applied)!=3 or len(pending)!=3:
            raise ValueError('invalid scale matrix')
        for row in applied+pending:
            finite_vector(row,3)
        scale=[reference[1]['cell_a'][axis]/reference[0]['cell_a'][axis] for axis in range(3)]
        first_applied=[applied[i][i] for i in range(3)]
        first_pending=[pending[i][i] for i in range(3)]
        shifted=[]
        for index in (1,2):
            a,b=gumol[index+1],reference[index]
            cell_error=max(abs(x-y) for x,y in zip(a['cell_a'],b['cell_a']))
            pos_error=max(abs(x-y) for va,vb in zip(a['positions_a'],b['positions_a']) for x,y in zip(va,vb))
            pressure_error=abs(a['pressure_bar']-b['pressure_bar'])
            shifted.append({'gumol_step':index+1,'reference_step':index,'same_physical_time':False,
                'max_cell_error_angstrom':cell_error,'max_position_error_angstrom':pos_error,
                'scalar_pressure_error_bar':pressure_error})
        maxima={field:max(item[field] for item in shifted) for field in ('max_cell_error_angstrom','max_position_error_angstrom','scalar_pressure_error_bar')}
        old_limits={'max_cell_error_angstrom':1e-6,'max_position_error_angstrom':1e-5,'scalar_pressure_error_bar':0.005}
        results.append({'dt_fs':key[0],'mode':key[1],'first_applied_scale':first_applied,
            'first_pending_scale':first_pending,'reference_first_scale':scale,
            'pending_scale_max_error':max(abs(x-y) for x,y in zip(first_pending,scale)),
            'mismatched_time_diagnostic':shifted,'maxima':maxima,
            'exceeds_original_limits':{k:maxima[k]>limit for k,limit in old_limits.items()}})
    return {'status':'completed','cases':results,'interpretation':'Offset frames are at different physical times and cannot validate a repair.'}


def main():
    raw=INPUT.read_bytes()
    data=json.loads(raw)
    result=analyze(data)
    paths=[Path(__file__),INPUT,PROTOCOL]
    record={'schema_version':1,'status':'completed','kind':'posthoc-legacy-offset-audit',
            'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            'original_status':data['status'],'result':result,
            'limitations':'Reused failed synthetic dataset; mismatched physical times; no repair or production validation.'}
    print(json.dumps(record,indent=2,allow_nan=False))

if __name__=='__main__':
    main()
