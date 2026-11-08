#!/usr/bin/env python3
"""Record the release CLI variable-cell integration and failure regression."""
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[2]
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'
OUTPUT=GATE/'amber-variable-cli-test-result.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    files=[Path(__file__).resolve(),ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'tests/agent-cli.rs',
           ROOT/'gumol-core/Cargo.toml',ROOT/'gumol-sim/Cargo.toml',ROOT/'gumol-input/Cargo.toml',
           GATE/'AMBER_VARIABLE_CELL_PROTOCOL.md']
    for directory in (ROOT/'src',ROOT/'gumol-core/src',ROOT/'gumol-sim/src',ROOT/'gumol-input/src'):
        files.extend(sorted(directory.rglob('*.rs')))
    pins={str(path.relative_to(ROOT)):sha(path) for path in files}
    command=['cargo','test','-p','gumol','--release','--test','agent-cli','experimental_variable_amber']
    env=dict(os.environ,RAYON_NUM_THREADS='1')
    run=subprocess.run(command,cwd=ROOT,env=env,text=True,capture_output=True,timeout=300)
    stable=all(sha(ROOT/path)==digest for path,digest in pins.items())
    passed=run.returncode==0 and stable and '2 passed; 0 failed' in run.stdout
    result={'schema_version':1,'status':'passed' if passed else 'failed','command':command,
            'environment':{'RAYON_NUM_THREADS':'1'},'exit_code':run.returncode,
            'source_sha256':pins,'source_unchanged':stable,
            'gumol_binary_sha256':sha(ROOT/'target/release/gumol'),
            'rustc_version':subprocess.check_output(['rustc','--version'],text=True).strip(),
            'cargo_version':subprocess.check_output(['cargo','--version'],text=True).strip(),
            'stdout':run.stdout,'stderr_sha256':hashlib.sha256(run.stderr.encode()).hexdigest(),
            'limitations':'Controlled synthetic Amber tests; no authentication, restart, production ensemble or membrane validation.'}
    OUTPUT.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if not passed:
        raise SystemExit(1)

if __name__=='__main__':
    main()
