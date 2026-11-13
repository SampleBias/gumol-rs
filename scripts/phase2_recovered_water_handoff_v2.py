#!/usr/bin/env python3
"""Run the existing finalizer and pilot gates against the recovered water run."""
import argparse
from pathlib import Path
import sys

import phase2
import phase2_matched_water_finalize as finalizer
import phase2_matched_water_recovery_v2 as recovery
import phase2_npt_membrane_pilot as pilot
import phase2_water_to_membrane as handoff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('role', choices=('finalizer', 'handoff', 'pilot'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.role != 'finalizer' and args.output is None:
        parser.error('handoff and pilot require --output')
    if args.role == 'finalizer' and args.output is not None:
        parser.error('finalizer does not accept --output')
    own_path = Path(__file__).resolve()
    own_sha = phase2.sha(own_path)
    pilot.WATER, pilot.FINAL_REPORT = recovery.RUN, recovery.REPORT
    if args.role == 'finalizer':
        finalizer.RUN, finalizer.REPORT = recovery.RUN, recovery.REPORT
        sys.argv = [str(Path(finalizer.__file__).resolve())]
        return finalizer.main()
    if args.role == 'pilot':
        sys.argv = [str(Path(pilot.__file__).resolve()), '--output', str(args.output)]
        return pilot.main()
    original_execute = handoff.execute

    def execute(command, output, name, timeout, env):
        if name == 'pilots':
            if phase2.sha(own_path) != own_sha:
                raise ValueError('recovery handoff wrapper changed while waiting')
            command = [sys.executable, str(own_path), 'pilot', '--output', str(output/'membrane-pilots')]
        return original_execute(command, output, name, timeout, env)

    handoff.execute = execute
    sys.argv = [str(Path(handoff.__file__).resolve()), '--output', str(args.output)]
    return handoff.main()


if __name__ == '__main__':
    raise SystemExit(main())
