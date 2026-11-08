#!/usr/bin/env python3
"""Make a temporary Ewald diagnostic with explicit alpha and kmax overrides."""
import argparse
import difflib
from pathlib import Path
import shutil

import prepare_reciprocal_rule_probe as prior

ROOT, GATE, REL = prior.ROOT, prior.GATE, prior.REL


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    dest = args.destination.resolve()
    patch_path = GATE/'ewald-split-diagnostic.patch'
    if dest.exists() or patch_path.exists():
        raise FileExistsError('use new paths')
    original = (ROOT/REL).read_text()
    modified = prior.candidate(original)
    anchor = '''        info!(
            "Setting Ewald summation parameters: cutoff = {}, alpha = {}, kmax = {}",
'''
    override = '''        // Diagnostic-only override: both values are explicit for split studies.
        let alpha: f64 = std::env::var("GUMOL_DIAGNOSTIC_EWALD_ALPHA")
            .expect("diagnostic alpha required").parse().expect("invalid diagnostic alpha");
        kmax = std::env::var("GUMOL_DIAGNOSTIC_EWALD_KMAX")
            .expect("diagnostic kmax required").parse().expect("invalid diagnostic kmax");
        assert!(alpha.is_finite() && alpha > 0.0 && kmax > 0 && kmax <= 96,
                "diagnostic parameters outside bounds");

'''
    if modified.count(anchor) != 1:
        raise ValueError('source anchor differs')
    modified = modified.replace(anchor, override + anchor, 1)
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
