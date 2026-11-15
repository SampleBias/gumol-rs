#!/usr/bin/env python3
"""Supervise the bounded recovered water study and its gated local handoff."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2_matched_water_recovery_v3 as recovery

LOGS = recovery.original.RECOVERY/'water-recovery-service-v3'
HANDOFF = recovery.original.RECOVERY/'water-to-membrane-recovery-handoff-v3'
WRAPPER = Path(__file__).resolve().parent/'phase2_recovered_water_handoff_v3.py'


def main():
    LOGS.mkdir(parents=True, exist_ok=False)
    children = {}
    handles = []
    def start(name, command):
        stdout = (LOGS/f'{name}.stdout').open('x')
        stderr = (LOGS/f'{name}.stderr').open('x')
        handles.extend((stdout, stderr))
        children[name] = subprocess.Popen(command, stdout=stdout, stderr=stderr,
                                          cwd=recovery.original.ROOT)
    def record(status, **extra):
        data = {'status': status, **extra}
        temp = LOGS/'status.tmp'
        temp.write_text(json.dumps(data, indent=2)+'\n')
        os.replace(temp, LOGS/'status.json')
    try:
        record('starting')
        start('controller', [sys.executable, str(Path(recovery.__file__).resolve())])
        deadline = time.monotonic()+300
        while not (recovery.RUN/'launch.json').exists():
            code = children['controller'].poll()
            if code is not None:
                raise RuntimeError(f'water controller exited before launch: {code}')
            if time.monotonic() >= deadline:
                raise TimeoutError('water controller did not create its launch record')
            time.sleep(1)
        start('finalizer', [sys.executable, str(WRAPPER), 'finalizer'])
        start('handoff', [sys.executable, str(WRAPPER), 'handoff', '--output', str(HANDOFF)])
        start('assessment_waiter', [sys.executable,
                                    str(Path(__file__).resolve().parent/'phase2_pilot_assessment_waiter_v2.py')])
        record('running', children={name: proc.pid for name, proc in children.items()})
        while any(proc.poll() is None for proc in children.values()):
            time.sleep(5)
        codes = {name: proc.returncode for name, proc in children.items()}
        record('completed' if all(code == 0 for code in codes.values()) else 'stopped', exit_codes=codes)
        return int(any(code != 0 for code in codes.values()))
    except Exception as error:
        record('stopped', failure=str(error))
        for proc in children.values():
            if proc.poll() is None:
                proc.terminate()
        for proc in children.values():
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
        return 1
    finally:
        for handle in handles:
            handle.close()


if __name__ == '__main__':
    raise SystemExit(main())
