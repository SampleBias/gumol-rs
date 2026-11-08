#!/usr/bin/env python3
"""Exercise the smoke inspector against a genuine, temporary CLI export."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from inspect_popc_smoke import inspect

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / 'target/release/gumol'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(*args):
    result = subprocess.run([str(BINARY), '--output-format', 'json', *map(str, args)],
                            capture_output=True, check=False, env={'RAYON_NUM_THREADS': '1'})
    if result.returncode:
        raise AssertionError(f'{args}: {result.stdout.decode()} {result.stderr.decode()}')
    return result.stdout


class SmokeInspectorTest(unittest.TestCase):
    def test_real_capture_and_corruption(self):
        self.assertTrue(BINARY.is_file(), 'build target/release/gumol first')
        with tempfile.TemporaryDirectory(prefix='gumol-smoke-inspector-') as tmp:
            base = Path(tmp)
            floats = lambda xs: ''.join(f'{v:16.8E}' for v in xs) + '\n'
            ints = lambda xs: ''.join(f'{v:8d}' for v in xs) + '\n'
            fields = [('CHARGE', '5E16.8', floats([0.]*4)), ('MASS', '5E16.8', floats([12.,1.,12.,1.])),
                      ('ATOM_TYPE_INDEX', '10I8', ints([1]*4)), ('NONBONDED_PARM_INDEX', '10I8', ints([1])),
                      ('BOND_FORCE_CONSTANT', '5E16.8', floats([100.])), ('BOND_EQUIL_VALUE', '5E16.8', floats([1.])),
                      ('BONDS_WITHOUT_HYDROGEN', '10I8', ints([0,3,1,6,9,1])),
                      ('LENNARD_JONES_ACOEF', '5E16.8', floats([0.])), ('LENNARD_JONES_BCOEF', '5E16.8', floats([0.])),
                      ('AMBER_ATOM_TYPE', '20a4', 'CT  CT  CT  CT  \n')]
            (base/'system.prmtop').write_text('%FLAG TITLE\n%FORMAT(20a4)\ntest\n' + ''.join(
                f'%FLAG {name}\n%FORMAT({fmt})\n{content}' for name, fmt, content in fields))
            (base/'system.inpcrd').write_text('dimers\n       4\n 14.6 0 0 -14.4 0 0 5 5 5 6 5 5\n'
                                              ' 0 0 0 0 0 0 0 0 0 0 0 0\n 30 30 30 90 90 90\n')
            config = base/'input.toml'
            config.write_text("""[input]
version = 1
[[systems]]
amber_prmtop = 'system.prmtop'
amber_inpcrd = 'system.inpcrd'
velocities = {init = '303.15 K', seed = 11}
[[simulations]]
nsteps = 2
outputs = [{type = 'Trajectory', file = 'out.trr', frequency = 1}]
[simulations.propagator]
type = 'MolecularDynamics'
timestep = '1 fs'
integrator = {type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}
thermostat = {type = 'CSVR', temperature = '303.15 K', timestep = 100, seed = 31}
""")
            selections = base/'selections.toml'
            selections.write_text("timestep = '1 fs'\nblock = '1 fs'\n[[observable]]\n"
                                  "name = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n")
            attempt, analysis = base/'attempt', base/'analysis'
            run('isolated-run', '--capture-final', '--experimental-variable-cell-large-smoke',
                '--run-id', 'inspector', '--attempt-id', '1', '--attempt', attempt, config)
            run('offline-analysis', '--attempt', attempt, '--selections', selections,
                '--output', analysis, '--accept-stored-coordinates')
            source_pin = sha((attempt/'record.json').read_bytes())
            analysis_pin = sha((analysis/'record.json').read_bytes())
            raw = run('verified-large-variable-cell-series', '--analysis', analysis,
                      '--record-sha256', source_pin, '--analysis-record-sha256', analysis_pin)
            path = base/'export.json'
            path.write_bytes(raw)
            actual = inspect(path, sha(raw), [1, 1])
            self.assertEqual(actual['scientific_gate'], 'not evaluated')
            self.assertEqual(actual['source']['record_sha256'], source_pin)
            self.assertEqual(actual['source']['analysis_record_sha256'], analysis_pin)
            self.assertEqual(len(actual['frames']), 2)
            self.assertAlmostEqual(actual['frames'][0]['area_per_supplied_leaflet_lipid_angstrom2'][0],
                                   actual['frames'][0]['cell_area_angstrom2'])
            with self.assertRaises(ValueError):
                inspect(path, '0'*64)
            original = json.loads(raw)
            changes = [lambda x: x['detail']['source']['execution_profile'].__setitem__('max_atoms', 40001),
                       lambda x: x['detail']['frames'][0].__setitem__('time_ps', -1),
                       lambda x: x['detail']['frames'][0]['a_angstrom'].__setitem__(1, 1),
                       lambda x: x['detail']['source'].__setitem__('record_digest_matched', False)]
            for change in changes:
                modified = copy.deepcopy(original)
                change(modified)
                changed = json.dumps(modified).encode()
                path.write_bytes(changed)
                with self.assertRaises(ValueError):
                    inspect(path, sha(changed))
            path.write_bytes(raw)
            with self.assertRaises(ValueError):
                inspect(path, sha(raw), [0, 1])


if __name__ == '__main__':
    unittest.main()
