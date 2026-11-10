#!/usr/bin/env python3
"""Check fresh local water molecular pressure trials against OpenMM."""
import argparse
import ctypes
import os
from pathlib import Path
import subprocess
import time

import phase2
import phase2_molecular_npt

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/local-water-molecular-trials-protocol-v1.json'
GPU_PROTOCOL = PROTOCOL.with_name('local-water-gpu-trials-protocol-v1.json')


def gpu_environment():
    rows = subprocess.check_output(['nvidia-smi', '--query-gpu=name,driver_version,compute_cap',
                                    '--format=csv,noheader,nounits'], text=True).strip().splitlines()
    if len(rows) != 1:
        raise ValueError('expected one visible GPU for the prospective device check')
    name, driver, capability = [item.strip() for item in rows[0].split(',')]
    if name != 'NVIDIA GeForce GTX 1650':
        raise ValueError(f'unexpected GPU: {name}')
    nvrtc_path = Path('/opt/cuda/lib64/libnvrtc.so').resolve()
    library = ctypes.CDLL(str(nvrtc_path))
    major, minor, count = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
    if library.nvrtcVersion(ctypes.byref(major), ctypes.byref(minor)) or library.nvrtcGetNumSupportedArchs(ctypes.byref(count)) or not 0 < count.value < 100:
        raise ValueError('NVRTC version or architecture query failed')
    archs = (ctypes.c_int * count.value)()
    if library.nvrtcGetSupportedArchs(archs):
        raise ValueError('NVRTC supported architecture query failed')
    if int(round(float(capability) * 10)) not in archs:
        raise ValueError('NVRTC does not support the visible GPU')
    return {'name': name, 'driver': driver, 'compute_capability': capability,
            'nvrtc_version': [major.value, minor.value], 'nvrtc_supported_architectures': list(archs),
            'nvrtc_path': str(nvrtc_path), 'nvrtc_sha256': phase2.sha(nvrtc_path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--gpu', action='store_true')
    args = parser.parse_args()
    binary, fixture, output = (p.resolve() for p in (args.binary, args.fixture, args.output))
    protocol_path = GPU_PROTOCOL if args.gpu else PROTOCOL
    protocol = phase2.load_json(protocol_path.read_text())
    if phase2.sha(fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
        raise ValueError('fresh fixture manifest differs')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if fixture_manifest['status'] != 'prepared-engineering-fixture':
        raise ValueError('fixture preparation did not pass')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture bytes changed: {name}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference force-field XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_molecular_npt.py',
             ROOT / 'scripts/phase2_nve.py', ROOT / 'examples/phase2_molecular_npt.rs',
             protocol_path, phase2_molecular_npt.PROTOCOL, phase2.PROFILE, binary, xml,
             fixture / 'manifest.json', fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, output)
    git = lambda *args: subprocess.check_output(['git', '-C', str(ROOT), *args])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'),
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    try:
        if args.gpu:
            report['gpu_environment'] = gpu_environment()
        for dt in (1, 2):
            directory = output / f'{dt}fs'
            directory.mkdir()
            command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                       str(dt), str(directory / 'constraints.jsonl')]
            if args.gpu:
                command.append('--gpu')
            case = {'timestep_fs': dt, 'command': command, 'status': 'running'}
            report['cases'].append(case)
            started = time.monotonic()
            with (directory / 'capture.json').open('x') as stdout, (directory / 'capture.stderr').open('x') as stderr:
                result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=600, check=False)
            case.update(exit_code=result.returncode, elapsed_seconds=time.monotonic()-started)
            if result.returncode:
                raise RuntimeError(f'{dt} fs capture failed; see retained stderr')
            case['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            if case['history']['constraint_count'] != 342:
                raise ValueError('constraint count differs')
            case['capture_sha256'] = phase2.sha(directory / 'capture.json')
            if args.gpu:
                capture = phase2.load_json((directory / 'capture.json').read_text())
                device = capture['device']
                expected = 1 + 1000 + sum(int(trial['accepted']) for trial in capture['trials']) + 40
                if not device or not device['required'] or device['minimum_atoms_override'] != 342 or device['pair_stats'] != [expected, 0, 0] or device['coulomb_stats'] != [expected, 0, 0]:
                    raise ValueError(f'{dt} fs required GPU counters differ: {device}')
                case['device'] = device
            case['reference'] = phase2_molecular_npt.reference(fixture, directory / 'capture.json')
            case['status'] = 'passed' if case['reference']['passed'] else 'reference_failed'
            print(f"{dt} fs: {case['status']}", flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during run')
        report['status'] = 'bounded_conditional_trials_passed' if all(c['status'] == 'passed' for c in report['cases']) else 'reference_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_conditional_trials_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
