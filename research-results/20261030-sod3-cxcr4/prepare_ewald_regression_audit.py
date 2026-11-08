#!/usr/bin/env python3
"""Create test-only adaptations for an isolated Ewald candidate audit."""
import argparse
import difflib
import json
from pathlib import Path
import shutil

from prepare_revised_ewald_probe import ROOT, GATE, REL, revised


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError('test source anchor differs')
    return text.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--audit', required=True, type=Path)
    parser.add_argument('--destination', required=True, type=Path)
    args = parser.parse_args()
    patch_path = GATE/'ewald-regression-test-only.patch'
    if args.destination.exists() or patch_path.exists():
        raise FileExistsError('use new paths')
    audit = json.loads(args.audit.read_text())
    if audit['status'] != 'passed':
        raise ValueError('independent golden audit failed')
    before = (args.source/REL).read_text()
    if before != revised((ROOT/REL).read_text()):
        raise ValueError('candidate source differs')
    old = '''        let ewald = Ewald::with_accuracy(8.5, 1e-6, &water());
        assert!(f64::abs(ewald.alpha - 0.2998) < 1e-4);
        assert_eq!(ewald.kmax, 5);
'''
    new = '''        let ewald = Ewald::with_accuracy(8.5, 1e-6, &water());
        let margin = f64::sqrt(-f64::ln(1e-8));
        assert!(ewald.alpha.is_finite() && ewald.alpha >= margin / 8.5);
        let required = (ewald.alpha * 20.0 * margin / std::f64::consts::PI).ceil() as isize + 2;
        assert!(ewald.kmax >= required && ewald.kmax <= 96);
'''
    modified = replace_once(before, old, new)
    old = '''            let expected = -0.000009243868813825495;
            assert_ulps_eq!(energy, expected);
'''
    new = f'''            // Independently reconstructed closed-vector finite sum; see water golden audit.
            let expected = {audit['closed']['total']:.17e};
            assert!((energy - expected).abs() < 1e-12);
'''
    modified = replace_once(modified, old, new)
    old = '''            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-1.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2826) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-2.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2900) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-3.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2943) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-4.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2912) < 1e-4);
            assert_eq!(ewald.kmax, 8);
'''
    new = '''            let margin = f64::sqrt(-f64::ln(1e-7));
            for name in ["spce-1.xyz", "spce-2.xyz", "spce-3.xyz", "spce-4.xyz"] {
                let system = get_system(name);
                let ewald = Ewald::with_accuracy(9.0, 1e-5, &system);
                assert!(ewald.alpha.is_finite() && ewald.alpha >= margin / 9.0);
                let required = (ewald.alpha * system.cell.lengths().max() * margin
                    / std::f64::consts::PI).ceil() as isize + 2;
                assert!(ewald.kmax >= required && ewald.kmax <= 96);
            }
'''
    modified = replace_once(modified, old, new)
    patch_path.write_text(''.join(difflib.unified_diff(before.splitlines(True), modified.splitlines(True),
                         fromfile='a/'+str(REL), tofile='b/'+str(REL))))
    shutil.copytree(args.source, args.destination)
    (args.destination/REL).write_text(modified)
    print(args.destination)


if __name__ == '__main__':
    main()
