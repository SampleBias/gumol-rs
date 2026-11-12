#!/usr/bin/env python3
"""Run the bounded POPC pilot-driver smoke and audit its outputs."""
import argparse
import json
import math
from pathlib import Path

import phase2
import phase2_npt_segment_audit
import phase2_npt_restart_membrane_validation_v2 as restart_validation
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'npt-membrane-pilot-smoke-v1.json'
SOURCE = RECOVERY/'npt-restart-candidate-v2'
PILOT_SOURCE = GATE/'npt-membrane-pilot.rs'
PILOT_BINARY = SOURCE/'target/release/examples/phase2_npt_membrane_pilot'
INSPECTOR = SOURCE/'target/release/examples/phase2_npt_checkpoint_inspect'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
PAIRED = RECOVERY/'membrane-paired-benchmark-v1'
RESTART = RECOVERY/'npt-restart-membrane-validation-v2'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    checks = [(PRESSURE/'manifest.json', 'fresh_pressure_manifest_sha256'),
              (PAIRED/'manifest.json', 'paired_benchmark_manifest_sha256'),
              (RESTART/'manifest.json', 'restart_validation_manifest_sha256'),
              (restart_validation.PATCH, 'candidate_patch_sha256'),
              (PILOT_SOURCE, 'pilot_source_sha256'),
              (SOURCE/'examples/phase2_npt_membrane_pilot.rs', 'pilot_source_sha256'),
              (PILOT_BINARY, 'pilot_binary_sha256'), (INSPECTOR, 'inspector_binary_sha256'),
              (ROOT/'scripts/phase2_npt_segment_audit.py', 'auditor_sha256')]
    for path, key in checks:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'predeclared smoke input differs: {path}')
    restart_validation.verify_patch()
    pressure = phase2.load_json((PRESSURE/'manifest.json').read_text())
    paired = phase2.load_json((PAIRED/'manifest.json').read_text())
    restart = phase2.load_json((RESTART/'manifest.json').read_text())
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or paired['status'] != 'completed' or restart['status'] != 'split_checkpoint_controls_passed'):
        raise ValueError('smoke prerequisites did not pass')
    reference = next(row for row in paired['cases']
                     if row['system'] == 'popc' and row['variant'] == 'baseline' and row['order'] == 1)
    top = BASE/'full-popc-source/popc-pairs-normalized.prmtop'
    coords = POPC/'reconstructed-v1/100000/frame.inpcrd'
    frame = PRESSURE/'popc-pressure-input.json'
    for path in (top, coords):
        if pressure['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'POPC ingredient differs: {path}')
    if pressure['output_sha256']['popc-pressure-input.json'] != phase2.sha(frame):
        raise ValueError('POPC initial frame differs')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations']}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'scripts/phase2_npt_restart_membrane_validation_v2.py', PROTOCOL,
                 *[p for p, _ in checks], top, coords, frame, SOURCE/'Cargo.lock']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((SOURCE/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        native = output/'native'
        resources = protocol['resources']
        run([PILOT_BINARY, top, coords, frame, '1000', 'popc', native, INSPECTOR,
             phase2.sha(PRESSURE/'manifest.json'), phase2.sha(PROTOCOL), 'smoke'], native,
            resources['wall_limit_seconds'], resources['address_limit_bytes'], parse_json=False)
        audited = phase2_npt_segment_audit.audit(native/'manifest.json', INSPECTOR,
                                                  require_frames=True, require_trials=True)
        phase2.write_json(native/'audit.json', audited)
        segments = audited['segments']
        if (len(segments) != 2 or [(s['start_step'], s['end_step']) for s in segments] != [(0, 4), (4, 8)]
                or sum(s['pressure_trials']['trials'] for s in segments) != 2):
            raise ValueError('pilot smoke segment schedule differs')
        decisions = []
        for name in ('trials-1.jsonl', 'trials-2.jsonl'):
            with (native/name).open() as stream:
                decisions.extend(phase2.load_json(line)['accepted'] for line in stream)
        with (native/'frames-2.jsonl').open() as stream:
            final = None
            for line in stream:
                final = phase2.load_json(line)
        if final is None or final['step'] != protocol['steps']:
            raise ValueError('pilot smoke final frame missing')
        temp_error = abs(final['temperature_k']-reference['sample']['temperature_k'])
        volume_error = abs(math.prod(final['box_nm'])-reference['sample']['volume_nm3'])
        report['comparison'] = {'decisions': decisions, 'reference_decisions': reference['decisions'],
                                'temperature_error_k': temp_error, 'volume_error_nm3': volume_error}
        if (decisions != reference['decisions'] or not math.isfinite(temp_error) or not math.isfinite(volume_error)
                or temp_error > protocol['temperature_limit_k'] or volume_error > protocol['volume_limit_nm3']):
            raise ValueError('pilot smoke differs from the paired native control')
        if any(phase2.sha(path) != value for path, value in pins.items()):
            raise ValueError('smoke input changed')
        restart_validation.verify_patch()
        report['status'] = 'pilot_driver_smoke_passed'
    except Exception as error:
        report['failure'] = str(error)
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                               if p.is_file() and 'sources' not in p.relative_to(output).parts}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({key: report.get(key) for key in ('status', 'failure', 'comparison')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
