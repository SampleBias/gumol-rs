#!/usr/bin/env python3
"""Run one bounded smoke command and retain its exit, wall time and child RSS."""
import argparse
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', required=True, type=Path)
    parser.add_argument('--stdout', required=True, type=Path)
    parser.add_argument('--stderr', required=True, type=Path)
    parser.add_argument('--timeout-seconds', type=float, default=600)
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ['--'] else args.command
    if not command or args.timeout_seconds <= 0:
        parser.error('a command and positive timeout are required')
    if any(p.exists() for p in (args.report, args.stdout, args.stderr)):
        raise FileExistsError('measurement output already exists')
    started = time.monotonic()
    with args.stdout.open('xb') as stdout, args.stderr.open('xb') as stderr:
        process = subprocess.Popen(command, stdout=stdout, stderr=stderr, start_new_session=True)
        try:
            return_code = process.wait(timeout=args.timeout_seconds)
            timed_out = False
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            return_code = process.wait()
            timed_out = True
    report = {'schema_version': 1, 'command': command, 'exit_code': return_code,
              'timed_out': timed_out, 'wall_seconds': time.monotonic()-started,
              'max_child_rss_kib_linux': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              'rss_scope': 'maximum RSS of an individual waited-for child or descendant; not concurrent aggregate',
              'stdout': str(args.stdout), 'stderr': str(args.stderr)}
    with args.report.open('x') as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps(report, indent=2))
    if return_code != 0 or timed_out:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
