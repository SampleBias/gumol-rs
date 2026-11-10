#!/usr/bin/env python3
"""Make a private, hash-checked bundle for a bounded cloud POPC capacity check."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BASE = Path('dev_archive/generated/phase2-build')
INPUTS = [BASE / 'full-popc-source/popc-pairs-normalized.prmtop',
          BASE / 'full-popc-continuous-9/stage-2.inpcrd',
          BASE / 'full-popc-continuous-9/manifest.json']
EXTRA = [Path('scripts/phase2_hf_capacity_job.sh'), Path('scripts/phase2_package_cloud_capacity.py'),
         Path('scripts/phase2_cuda_preflight.py'),
         Path('research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-100-step-protocol-v1.json')]
FOLLOWUP = [Path('dev_archive/generated/phase2-hf-capacity-100-20261110/output/capacity/manifest.json'),
            Path('dev_archive/generated/phase2-hf-capacity-resource-v3-20261110/output/capacity/manifest.json'),
            Path('research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-capacity-100-step-resource-followup-v1.json')]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--include-resource-followup', action='store_true')
    args = parser.parse_args()
    output = args.output.resolve()
    if not output.is_relative_to((ROOT / 'dev_archive/generated').resolve()):
        raise ValueError('bundle must be written under the ignored generated directory')
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    prep = json.loads((ROOT / INPUTS[2]).read_text())
    if (prep['status'] != 'constrained_minimization_screens_passed' or
            prep['measurements']['candidate_coordinates_sha256'] != sha(ROOT / INPUTS[1]) or
            prep['input_sha256'].get(str((ROOT / INPUTS[0]).resolve())) != sha(ROOT / INPUTS[0])):
        raise ValueError('recovered POPC preparation inputs differ from the passing manifest')
    tracked = [Path(name.decode()) for name in git('ls-files', '-z').split(b'\0') if name]
    paths = sorted(set(tracked + INPUTS + EXTRA + (FOLLOWUP if args.include_resource_followup else [])))
    output.mkdir(parents=True, exist_ok=False)
    hashes = {}
    for relative in paths:
        source = ROOT / relative
        if not source.is_file() or not source.resolve().is_relative_to(ROOT):
            raise ValueError(f'unsupported or missing source: {relative}')
        destination = output / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        digest = sha(source)
        shutil.copy2(source, destination)
        if sha(source) != digest or sha(destination) != digest:
            raise ValueError(f'file changed while packaging: {relative}')
        hashes[str(relative)] = digest
    (output / 'phase2-capacity-source.patch').write_bytes(diff)
    hashes['phase2-capacity-source.patch'] = sha(output / 'phase2-capacity-source.patch')
    if git('rev-parse', 'HEAD').decode().strip() != commit or git('diff', '--binary') != diff:
        raise ValueError('tracked source changed during packaging')
    result = {'schema_version': 1, 'source_commit': commit, 'source_diff_sha256': hashes['phase2-capacity-source.patch'],
              'scope': 'Private source and prepared POPC inputs for a 10-step CPU/GPU capacity measurement only.',
              'required_mount': str(ROOT), 'preparation_manifest_sha256': sha(ROOT / INPUTS[2]), 'files': hashes}
    (output / 'phase2-capacity-bundle-manifest.json').write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(output), 'files': len(hashes), 'commit': commit,
                      'bundle_manifest_sha256': sha(output / 'phase2-capacity-bundle-manifest.json')}))


if __name__ == '__main__':
    main()
