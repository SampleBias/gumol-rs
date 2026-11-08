#!/usr/bin/env python3
"""Check diagnostic Ewald input and reciprocal-budget rejection."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from validate_reciprocal_rule import CELLS,coordinates,frame,topology

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('candidate','experiment','work-dir','output'):
        parser.add_argument('--'+name,required=True,type=Path)
    args=parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    data=json.loads(args.experiment.read_text())
    if data['failure'] is not None or data['input_sha256'].get(str(args.candidate))!=sha(args.candidate):
        raise ValueError('candidate differs from held-out experiment')
    paths=[args.candidate,args.experiment,Path(__file__).resolve(),
           ROOT/'research-results/20261030-sod3-cxcr4/validate_reciprocal_rule.py',
           GATE/'RECIPROCAL_RULE_WATER_PRECISION_PROTOCOL.md']
    pins={str(p):sha(p) for p in paths}
    args.work_dir.mkdir(parents=True)
    top=args.work_dir/'fixture.prmtop';top.write_text(topology())
    normal=args.work_dir/'normal.inpcrd';normal.write_text(coordinates(frame(CELLS[0],0),CELLS[0]))
    # Amber restart box fields have width 12; 1000.0000000 would overflow.
    large_box=CELLS[0].copy();large_box[2]=900
    oversized=args.work_dir/'oversized.inpcrd';oversized.write_text(coordinates(frame(large_box,0),large_box))
    env=dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1')
    tests=[]
    for name,crd,accuracy,expected in (
        ('zero-accuracy',normal,'0','Amber Ewald accuracy must be positive'),
        ('negative-accuracy',normal,'-1','Amber Ewald accuracy must be positive'),
        ('unit-accuracy',normal,'1','diagnostic Ewald accuracy/cutoff outside supported range'),
        ('nan-accuracy',normal,'NaN','diagnostic Ewald accuracy/cutoff outside supported range'),
        ('oversized-reciprocal-budget',oversized,'1e-7','diagnostic Ewald reciprocal budget exceeded')):
        proc=subprocess.run([str(args.candidate.resolve()),str(top.resolve()),str(crd.resolve()),accuracy],
                            capture_output=True,text=True,env=env,timeout=10)
        tests.append({'name':name,'exit_code':proc.returncode,'stderr':proc.stderr[-2000:],
                      'stderr_contains_expected':expected in proc.stderr,
                      'stdout_empty':not proc.stdout.strip(),
                      'passed':proc.returncode!=0 and expected in proc.stderr and not proc.stdout.strip()})
    if any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('inputs changed')
    report={'schema_version':1,'kind':'reciprocal-rule-rejection-check',
            'status':'passed' if all(x['passed'] for x in tests) else 'failed','input_sha256':pins,'cases':tests,
            'limitations':'Diagnostic probe rejection only; no general resource bound or production safety guarantee.'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':report['status'],'cases':tests},indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
