#!/usr/bin/env python3
"""Prepare explicit Amber topologies for a device-required research test."""
import json
from pathlib import Path

import prepare_pme_amber_pairs_candidate as prepare
import validate_ewald_charge_virial as base
import validate_phase02_amber_ewald_pairs as pairs
import validate_phase02_amber_lj as lj

GATE = base.GATE
REPORT = GATE/'pme-amber-gpu-fixtures.json'
PROTOCOL = GATE/'PME_AMBER_GPU_SPECIAL_PAIRS_PROTOCOL.md'
SOURCE = base.ROOT/'research-results/20261030-sod3-cxcr4/pme_amber_gpu_pairs_test.rs'
TARGET = prepare.DEST/'tests/phase2_pme_amber_gpu'
TEST_TARGET = prepare.DEST/'tests/pme_amber_gpu_pairs_test.rs'
SPECIAL = GATE/'pme-amber-special-pairs.json'


def main():
    if REPORT.exists() or TARGET.exists() or TEST_TARGET.exists():
        raise FileExistsError('fixture report, test or directory already exists')
    result = json.loads(SPECIAL.read_text())
    fixture = json.loads(pairs.FIXTURE.read_text())
    if result['status'] != 'passed':
        raise ValueError('CPU comparison has not passed')
    for p in (prepare.DEST/prepare.REL,
              prepare.DEST/'gumol-core/src/energy/global/ewald.rs',
              prepare.DEST/'gumol-core/src/energy/global/pme.rs'):
        if base.sha(p) != result['input_sha256'][str(p)]:
            raise ValueError('candidate source differs from reference comparison')
    charges = fixture['charges_e']
    charged = list(charges)
    charged[-1] += .5
    TARGET.mkdir(parents=True)
    (TARGET/'frame0.inpcrd').write_text(lj.inpcrd(fixture['frames_nm'][0]))
    for name, pattern, scee, removed in (
        ('scee12', charges, 1.2, False), ('scee20', charges, 2.0, False),
        ('wrong_scee', charges, 1.0, False), ('missing_exclusion', charges, 1.2, True),
        ('charged', charged, 1.2, False)):
        (TARGET/f'{name}.prmtop').write_text(pairs.amber_topology(pattern, scee, removed))
    TEST_TARGET.write_bytes(SOURCE.read_bytes())
    paths = [SOURCE, PROTOCOL, SPECIAL, pairs.FIXTURE, Path(__file__).resolve(),
             Path(pairs.__file__).resolve(), Path(lj.__file__).resolve()]
    report = {'schema_version': 1, 'status': 'prepared',
              'input_sha256': {str(p): base.sha(p) for p in paths},
              'output_sha256': {str(p): base.sha(p) for p in sorted(TARGET.iterdir())+[TEST_TARGET]},
              'limitations': 'Synthetic fixtures for device/CPU interface comparison only.'}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2)
        out.write('\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
