#!/usr/bin/env python3
"""Wait for the bounded water run and write a verified, durable summary."""
import argparse
import json
import os
from pathlib import Path
import time

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
RUN = ROOT/'dev_archive/generated/phase2-recovery-20261110/matched-water-ensemble-long-v1'
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
REPORT = GATE/'MATCHED_WATER_ENSEMBLE_FINAL_20261112.md'


def render(data, manifest_sha, verified_count):
    lines = ['# Matched-momentum water ensemble final assessment', '',
             f"**Recorded status:** `{data['status']}`.", '',
             'This report summarizes the prospective local water investigation in the '
             '[run record](MATCHED_WATER_ENSEMBLE_20261112.md). The previous 220 ps '
             'unresolved outcomes remain recorded. Neither a passing engineering '
             'screen nor this water fixture establishes membrane equilibration, '
             'legacy pressure feedback, GPU qualification or full Phase 2 acceptance.', '',
             f'Final manifest SHA-256: `{manifest_sha}`. Verified output files: {verified_count}.', '']
    if data.get('error'):
        lines.extend([f"The controller recorded an error: `{data['error']}`.", ''])
    lines.extend(['| Timestep | Replica | Status | Native wall seconds | Reference wall seconds | Native COM fraction max | Reference COM fraction max |',
                  '| --- | ---: | --- | ---: | ---: | ---: | ---: |'])
    for case in sorted(data.get('cases', []), key=lambda c: (c['timestep_fs'], c['replica'])):
        def value(name, fmt):
            v = case.get(name)
            return format(v, fmt) if isinstance(v, (int, float)) else 'not available'
        lines.append(f"| {case['timestep_fs']} fs | {case['replica']} | {case['status']} | "
                     f"{value('native_elapsed_seconds', '.1f')} | {value('reference_elapsed_seconds', '.1f')} | "
                     f"{value('native_com_fraction_max', '.3g')} | {value('reference_com_fraction_max', '.3g')} |")
    assessments = data.get('ensemble_assessment', {})
    if assessments:
        lines.extend(['', '| Timestep | Metric | Screen | Difference | Interval | Margin | ESS | Stationarity |',
                      '| --- | --- | --- | ---: | --- | ---: | --- | --- |'])
        for dt in ('1', '2'):
            entry = assessments.get(dt, {})
            for metric, value in entry.get('metrics', {}).items():
                low, high = value['interval']
                lines.append(f"| {dt} fs | {metric} | {value['status']} | {value['difference']:.6g} | "
                             f"[{low:.6g}, {high:.6g}] | {value['margin']:.6g} | "
                             f"{'met' if value['ess_met'] else 'unresolved'} | "
                             f"{'met' if value['stationarity_screen_met'] else 'unresolved'} |")
    lines.extend(['', 'The analysis retains the frozen warmup, all replicas and the original '
                  'equivalence, effective-sample-size and stationarity screens. The '
                  'engines use different thermostats and pressure algorithms despite '
                  'matching the step-end momentum projection and internal degrees of freedom.', ''])
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait-seconds', type=int, default=90000)
    args = parser.parse_args()
    if args.wait_seconds < 0 or args.wait_seconds > 90000:
        raise ValueError('wait must be between 0 and 90000 seconds')
    out = RUN/'finalization-v1'
    out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    source_sha = phase2.sha(Path(__file__).resolve())
    result = {'schema_version': 1, 'status': 'failed', 'source_sha256': source_sha}
    try:
        path = RUN/'manifest.json'
        while not path.exists():
            if time.monotonic()-started >= args.wait_seconds:
                raise TimeoutError('investigation manifest not produced within finalizer wait')
            time.sleep(min(10, max(0.01, args.wait_seconds-(time.monotonic()-started))))
        # The controller creates the manifest before flushing its contents.
        for attempt in range(30):
            try:
                data = phase2.load_json(path.read_text())
                break
            except (ValueError, OSError):
                if attempt == 29:
                    raise
                time.sleep(1)
        if data.get('status') == 'running':
            raise ValueError('controller manifest is not final')
        cases = data.get('cases', [])
        files = []
        for case in cases:
            directory = RUN/f"{case['timestep_fs']}fs-{case['replica']}"
            files.extend((directory/name, digest) for name, digest in case.get('output_sha256', {}).items())
        changed = [str(p) for p, digest in files if not p.is_file() or phase2.sha(p) != digest]
        if changed:
            raise ValueError(f'case output hash mismatch: {changed[0]}')
        successful_status = data.get('status') in ('matched_water_engineering_screens_passed_qualification_open',
                                                    'matched_water_ensemble_unresolved')
        if successful_status and (len(cases) != 6 or
                {(c.get('timestep_fs'), c.get('replica')) for c in cases} !=
                {(dt, replica) for dt in (1, 2) for replica in (1, 2, 3)} or
                not all(c.get('status') == 'completed' and c.get('worker_exit_code') == 0
                        and not c.get('worker_timed_out') for c in cases)):
            raise ValueError('completed investigation does not contain six complete cases')
        if data.get('ensemble_assessment') is not None:
            source = ROOT/'scripts/phase2_ensemble.py'
            if data['input_sha256'].get(str(source)) != phase2.sha(source):
                raise ValueError('ensemble analysis source changed; cannot independently recompute')
            if phase2_ensemble.compare_replicas(cases) != data.get('ensemble_assessment'):
                raise ValueError('recomputed ensemble assessment differs')
        if phase2.sha(Path(__file__).resolve()) != source_sha:
            raise ValueError('finalizer source changed during wait')
        manifest_sha = phase2.sha(path)
        summary = render(data, manifest_sha, len(files))
        with REPORT.open('x') as stream:
            stream.write(summary)
            stream.flush()
            os.fsync(stream.fileno())
        result.update(status='final_summary_written', investigation_status=data['status'],
                      investigation_manifest_sha256=manifest_sha, verified_outputs=len(files),
                      report=str(REPORT), report_sha256=phase2.sha(REPORT))
    except Exception as error:
        result['failure'] = str(error)
    result['wall_seconds'] = time.monotonic()-started
    phase2.write_json(out/'manifest.json', result)
    print(json.dumps(result, allow_nan=False), flush=True)
    return int(result['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
