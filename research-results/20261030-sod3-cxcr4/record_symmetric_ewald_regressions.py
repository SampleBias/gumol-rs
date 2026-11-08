#!/usr/bin/env python3
"""Retain the isolated Ewald probe's baseline and candidate test outcomes."""
import argparse
import hashlib
import json
from pathlib import Path
import re


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('report exists')
    names=['gumol-symmetric-ewald-core-tests.log','gumol-symmetric-ewald-core-tests-with-fixtures.log',
           'gumol-symmetric-ewald-baseline-golden.log','gumol-symmetric-ewald-build.log']
    paths=[args.archive/name for name in names]
    initial,candidate,baseline,_=[p.read_text() for p in paths]
    if ('No such file or directory' not in initial or
        not re.search(r'test result: FAILED\. 23 passed; 19 failed',initial) or
        not re.search(r'test result: FAILED\. 41 passed; 1 failed',candidate) or
        not re.search(r'test result: ok\. 1 passed; 0 failed',baseline) or
        'energy::global::ewald::tests::molecules::energy' not in candidate):
        raise ValueError('unexpected test log identity')
    result={'schema_version':1,'kind':'symmetric-ewald-core-regression-audit',
            'status':'candidate_failed_one_test','input_sha256':{str(p):sha(p) for p in paths},
            'initial_attempt':'23 passed, 19 failed; 18 failures were caused by omitted test fixtures, and the exact-energy test also failed.',
            'with_fixtures':'41 passed, one exact-energy golden assertion failed.',
            'baseline_exact_energy_test':'passed',
            'candidate_exact_energy_internal':-9.243861841276221e-6,
            'recorded_expected_energy_internal':-9.243868813825495e-6,
            'limitations':'The exact assertion detects a changed finite sum; its failure alone does not establish which result is physically correct.'}
    with args.output.open('x') as file:
        json.dump(result,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'status':result['status'],'path':str(args.output)},indent=2))


if __name__=='__main__':
    main()
