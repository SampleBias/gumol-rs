#!/usr/bin/env python3
"""Build an isolated conservative Ewald splitting/index heuristic."""
import argparse
import difflib
from pathlib import Path
import shutil

import prepare_symmetric_ewald_probe as prior

ROOT,GATE,REL=prior.ROOT,prior.GATE,prior.REL


def candidate(source):
    source=prior.candidate(source)
    anchor='''        let min_length = lengths.max(); // isolated diagnostic: longest axis
'''
    replacement='''        // Isolated diagnostic only: limit the screened real-space tail.
        if !accuracy.is_finite() || accuracy <= 0.0 || accuracy >= 1.0 || cutoff <= 0.0 {
            panic!("diagnostic Ewald accuracy/cutoff outside supported range");
        }
        let alpha = alpha.max(f64::sqrt(-f64::ln(accuracy)) / cutoff);
        let min_length = lengths.max(); // isolated diagnostic: longest axis
'''
    if source.count(anchor)!=1:
        raise ValueError('alpha anchor differs')
    source=source.replace(anchor,replacement,1)
    anchor='''        info!(
            "Setting Ewald summation parameters: cutoff = {}, alpha = {}, kmax = {}",
'''
    replacement='''        let envelope = (alpha * lengths.max() / PI * f64::sqrt(-f64::ln(accuracy))).ceil();
        if !envelope.is_finite() || envelope < 0.0 || envelope > 94.0 {
            panic!("diagnostic Ewald reciprocal budget exceeded");
        }
        kmax = kmax.max(envelope as usize + 2);
        if kmax > 96 {
            panic!("diagnostic Ewald reciprocal budget exceeded");
        }

        info!(
            "Setting Ewald summation parameters: cutoff = {}, alpha = {}, kmax = {}",
'''
    if source.count(anchor)!=1:
        raise ValueError('kmax anchor differs')
    source=source.replace(anchor,replacement,1)
    old='''        while error(kmax as f64) > accuracy {
            kmax += 1;
        }
'''
    new='''        while error(kmax as f64) > accuracy {
            kmax += 1;
            if kmax > 96 {
                panic!("diagnostic Ewald reciprocal budget exceeded");
            }
        }
'''
    if source.count(old)!=1:
        raise ValueError('iteration anchor differs')
    return source.replace(old,new,1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    args=parser.parse_args()
    dest=args.destination.resolve()
    if dest.exists():
        raise FileExistsError('destination exists')
    source=(ROOT/REL).read_text();modified=candidate(source)
    patch=''.join(difflib.unified_diff(source.splitlines(True),modified.splitlines(True),
                                     fromfile='a/'+str(REL),tofile='b/'+str(REL)))
    path=GATE/'reciprocal-rule-experimental.patch'
    if path.exists() and path.read_text()!=patch:
        raise ValueError('existing patch differs')
    if not path.exists():
        path.write_text(patch)
    dest.mkdir(parents=True)
    for name in ('Cargo.toml','Cargo.lock','README.md','build.rs','rust-toolchain.toml','rustfmt.toml'):
        shutil.copy2(ROOT/name,dest/name)
    for name in ('gumol-core','gumol-sim','gumol-input','gumol-gpu','src','examples','tutorials','benches'):
        shutil.copytree(ROOT/name,dest/name,ignore=shutil.ignore_patterns('target','__pycache__'))
    (dest/REL).write_text(modified)
    print(dest)


if __name__=='__main__':
    main()
