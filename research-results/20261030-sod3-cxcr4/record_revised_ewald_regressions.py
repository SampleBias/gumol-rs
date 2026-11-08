#!/usr/bin/env python3
"""Pin unchanged and test-adapted isolated Ewald regression results."""
import argparse
import difflib
import hashlib
import json
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[2]
REL=Path('gumol-core/src/energy/global/ewald.rs')
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('candidate','test-tree','original-log','adapted-log','water-audit','output'):
        parser.add_argument('--'+name,required=True,type=Path)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('use new path')
    original=args.original_log.read_text();adapted=args.adapted_log.read_text()
    expected=('energy::global::ewald::tests::molecules::energy',
              'energy::global::ewald::tests::nist::with_accuracy',
              'energy::global::ewald::tests::with_accuracy')
    if not re.search(r'test result: FAILED\. 39 passed; 3 failed;',original):
        raise ValueError('unexpected original test summary')
    if not re.search(r'test result: ok\. 42 passed; 0 failed;',adapted):
        raise ValueError('adapted test suite did not pass')
    failures=original.split('\nfailures:\n')[-1].split('\n\ntest result:')[0]
    if set(failures.split())!=set(expected):
        raise ValueError('unexpected original failures')
    if json.loads(args.water_audit.read_text())['status']!='passed':
        raise ValueError('water audit did not pass')
    before=(args.candidate/REL).read_text();after=(args.test_tree/REL).read_text()
    patch=''.join(difflib.unified_diff(before.splitlines(True),after.splitlines(True),
                                      fromfile='a/'+str(REL),tofile='b/'+str(REL)))
    if patch!=(GATE/'ewald-regression-test-only.patch').read_text():
        raise ValueError('test patch differs')
    paths=[args.candidate/REL,args.test_tree/REL,args.original_log,args.adapted_log,args.water_audit,
           Path(__file__).resolve(),GATE/'ewald-regression-test-only.patch',GATE/'EWALD_REGRESSION_AUDIT_PROTOCOL.md',
           ROOT/'research-results/20261030-sod3-cxcr4/prepare_ewald_regression_audit.py']
    pins={str(p):sha(p) for p in paths}
    report={'schema_version':1,'kind':'isolated-ewald-regression-audit','status':'completed',
            'input_sha256':pins,'unchanged_tests':{'passed':39,'failed':3,'failures':list(expected)},
            'test_adapted':{'passed':42,'failed':0},
            'limitations':'Test-only patch; original failures remain. Passing adapted tests does not validate production physics.'}
    if any(sha(Path(p))!=h for p,h in pins.items()):
        raise ValueError('inputs changed')
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
