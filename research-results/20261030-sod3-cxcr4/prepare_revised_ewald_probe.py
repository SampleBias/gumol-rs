#!/usr/bin/env python3
"""Prepare a research-only Ewald parameter-selection margin."""
import argparse
import difflib
from pathlib import Path
import shutil

import prepare_reciprocal_rule_probe as prior

ROOT, GATE, REL = prior.ROOT, prior.GATE, prior.REL


def revised(source):
    source = prior.candidate(source)
    anchor = '''    pub fn with_accuracy(cutoff: f64, accuracy: f64, configuration: &Configuration) -> Ewald {
'''
    addition = '''        // Diagnostic-only selection margin; this is not a rigorous error bound.
        if !accuracy.is_finite() || accuracy <= 0.0 || accuracy >= 1.0
            || !cutoff.is_finite() || cutoff <= 0.0 || accuracy * 0.01 == 0.0 {
            panic!("diagnostic Ewald input outside supported range");
        }
        let accuracy = accuracy * 0.01;
'''
    if source.count(anchor) != 1:
        raise ValueError('source anchor differs')
    return source.replace(anchor, anchor+addition, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    dest = args.destination.resolve()
    patch_path = GATE/'ewald-revised-rule-experimental.patch'
    if dest.exists() or patch_path.exists():
        raise FileExistsError('use new paths')
    original = (ROOT/REL).read_text()
    modified = revised(original)
    patch = ''.join(difflib.unified_diff(original.splitlines(True), modified.splitlines(True),
                                        fromfile='a/'+str(REL), tofile='b/'+str(REL)))
    patch_path.write_text(patch)
    dest.mkdir(parents=True)
    for name in ('Cargo.toml', 'Cargo.lock', 'README.md', 'build.rs', 'rust-toolchain.toml', 'rustfmt.toml'):
        shutil.copy2(ROOT/name, dest/name)
    for name in ('gumol-core', 'gumol-sim', 'gumol-input', 'gumol-gpu', 'src', 'examples', 'tutorials', 'benches'):
        shutil.copytree(ROOT/name, dest/name, ignore=shutil.ignore_patterns('target', '__pycache__'))
    (dest/REL).write_text(modified)
    print(dest)


if __name__ == '__main__':
    main()
