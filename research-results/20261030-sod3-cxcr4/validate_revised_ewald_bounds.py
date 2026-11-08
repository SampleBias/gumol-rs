#!/usr/bin/env python3
"""Check revised diagnostic's invalid inputs and explicit tolerance mapping."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('old-binary', 'new-binary', 'prior', 'revised', 'fixture-dir', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('use new path')
    old = json.loads(args.prior.read_text())
    new = json.loads(args.revised.read_text())
    for report, binary in ((old,args.old_binary),(new,args.new_binary)):
        if report['status'] != 'passed' or report['input_sha256'].get(str(binary)) != sha(binary):
            raise ValueError('binary or experiment differs')
    top = args.fixture_dir/'six-charge.prmtop'
    crd = args.fixture_dir/'cell-0-frame-0-axis-012.inpcrd'
    if sha(top) != old['topology_sha256'] or sha(crd) != old['cases'][0]['coordinate_sha256']:
        raise ValueError('fixture differs')
    paths = [args.old_binary,args.new_binary,args.prior,args.revised,top,crd,Path(__file__).resolve()]
    pins = {str(p):sha(p) for p in paths}
    env = dict(os.environ,RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    rejections = []
    for value in ('0','-1','1','NaN','1e-323'):
        proc = subprocess.run([str(args.new_binary.resolve()),str(top.resolve()),str(crd.resolve()),value],
                              env=env,capture_output=True,text=True,timeout=10)
        rejections.append({'accuracy':value,'exit_code':proc.returncode,'stdout_empty':not proc.stdout.strip(),
                           'stderr':proc.stderr[-1000:], 'passed':proc.returncode != 0 and not proc.stdout.strip()})
    outputs = []
    for binary,accuracy in ((args.old_binary,'1e-7'),(args.new_binary,'1e-5')):
        proc = subprocess.run([str(binary.resolve()),str(top.resolve()),str(crd.resolve()),accuracy],
                              env=env,capture_output=True,text=True,timeout=20,check=True)
        lines = proc.stdout.splitlines()
        parameter = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)',proc.stderr)
        if len(lines)!=7 or parameter is None or lines[0].split()[0]!='energy_kj_mol':
            raise ValueError('bad snapshot')
        outputs.append((float(lines[0].split()[1]),np.array([[float(x) for x in line.split()] for line in lines[1:]]),
                        float(parameter[1]),int(parameter[2])))
    energy_diff = abs(outputs[0][0]-outputs[1][0])
    force_diff = float(np.max(np.abs(outputs[0][1]-outputs[1][1])))
    alpha_diff = abs(outputs[0][2]-outputs[1][2])
    mapping = {'energy_difference':energy_diff,'max_force_difference':force_diff,'alpha_difference':alpha_diff,
               'old_kmax':outputs[0][3],'new_kmax':outputs[1][3],
               'passed':energy_diff<1e-8 and force_diff<1e-7 and alpha_diff<1e-14 and outputs[0][3]==outputs[1][3]}
    if any(sha(Path(p)) != h for p,h in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version':1,'kind':'revised-ewald-diagnostic-boundary-check',
              'status':'passed' if all(x['passed'] for x in rejections) and mapping['passed'] else 'failed',
              'input_sha256':pins,'rejections':rejections,'mapping':mapping,
              'limitations':'Diagnostic example panics on invalid input; not production error handling.'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(report,indent=2))
    if report['status']!='passed':
        raise SystemExit(1)


if __name__=='__main__':
    main()
