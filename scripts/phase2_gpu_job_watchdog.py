#!/usr/bin/env python3
"""Bound a cloud job and preserve its local scratch outputs after failure."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


class Interrupted(Exception):
    pass


def run(command, scratch, output, timeout):
    if not command or timeout <= 0 or timeout > 3000:
        raise ValueError('command and deadline from 1 to 3000 seconds are required')
    scratch = scratch.resolve()
    output = output.resolve()
    if scratch == output or scratch in output.parents or output in scratch.parents:
        raise ValueError('scratch and output must be separate directories')
    scratch.mkdir(mode=0o700, parents=True, exist_ok=False)
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    work = scratch / 'work'
    artifacts = scratch / 'artifacts'
    work.mkdir(mode=0o700)
    artifacts.mkdir(mode=0o700)
    started = time.monotonic()
    result = {'schema_version': 1, 'status': 'failed_or_incomplete',
              'timeout_seconds': timeout, 'command': command}
    child = None

    def interrupt(signum, _frame):
        raise Interrupted(f'received signal {signum}')

    previous = {sig: signal.signal(sig, interrupt) for sig in (signal.SIGTERM, signal.SIGINT)}
    try:
        env = dict(os.environ, PHASE2_GPU_WORK_DIR=str(work), PHASE2_GPU_ARTIFACT_DIR=str(artifacts),
                   PHASE2_GPU_SHARE_PROCESS_GROUP='1',
                   PHASE2_GPU_DEADLINE_SECONDS=str(timeout))
        with (artifacts / 'job-stdout.log').open('x') as out, (artifacts / 'job-stderr.log').open('x') as err:
            child = subprocess.Popen(command, env=env, stdout=out, stderr=err, start_new_session=True)
            try:
                code = child.wait(timeout=max(0.001, timeout - (time.monotonic() - started)))
                result.update(exit_code=code, timed_out=False)
                if code == 0:
                    result['status'] = 'command_completed'
            except subprocess.TimeoutExpired:
                result.update(timed_out=True, failure='work deadline exceeded')
    except Exception as error:
        result['failure'] = f'{type(error).__name__}: {error}'
    finally:
        if child is not None:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            if child.poll() is None:
                child.wait()
                result['exit_code'] = child.returncode
        for sig, old_handler in previous.items():
            signal.signal(sig, old_handler)
    result['work_seconds'] = time.monotonic() - started
    try:
        files = {}
        for source in sorted(artifacts.rglob('*')):
            if source.is_symlink():
                raise ValueError(f'symlink in scratch output: {source.relative_to(artifacts)}')
            if source.is_file():
                name = source.relative_to(artifacts)
                target = output / name
                target.parent.mkdir(parents=True, exist_ok=True)
                with source.open('rb') as src, target.open('xb') as dst:
                    shutil.copyfileobj(src, dst)
                    dst.flush()
                    os.fsync(dst.fileno())
                files[str(name)] = digest(target)
                if files[str(name)] != digest(source):
                    raise ValueError(f'copied output differs: {name}')
        result['outputs_sha256'] = files
    except Exception as error:
        result['status'] = 'failed_or_incomplete'
        result['publication_failure'] = f'{type(error).__name__}: {error}'
    result['total_seconds'] = time.monotonic() - started
    with (output / 'watchdog-result.json').open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--timeout', type=int, default=3000)
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ['--'] else args.command
    result = run(command, args.scratch, args.output, args.timeout)
    print(json.dumps({'status': result['status'], 'failure': result.get('failure')}))
    return int(result['status'] != 'command_completed')


if __name__ == '__main__':
    sys.exit(main())
