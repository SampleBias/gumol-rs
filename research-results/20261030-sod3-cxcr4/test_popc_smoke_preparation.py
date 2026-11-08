#!/usr/bin/env python3
import json
from pathlib import Path
import subprocess
import struct
import sys
import tempfile
import unittest

import numpy as np
import openmm as mm
from openmm import unit
from audit_popc_smoke_patch import bonded
from audit_popc_smoke_constraints import decoded
from prepare_popc_smoke_patch import minimum_heavy_distance


class PopcPreparationTest(unittest.TestCase):
    def test_captured_float_decoder_rejects_nonfinite(self):
        self.assertEqual(decoded(struct.pack('>d', 1.25).hex()), 1.25)
        with self.assertRaises(ValueError):
            decoded(struct.pack('>d', float('nan')).hex())

    def test_heavy_distance_wraps_and_excludes_same_molecule(self):
        xyz = np.array([[0.1, 0, 0], [9.8, 0, 0], [0.15, 0, 0], [5, 0, 0]])
        groups = np.array([0, 1, 0, 2])
        masses = np.array([12, 16, 12, 1])
        distance, pair = minimum_heavy_distance(xyz, groups, masses, np.array([10, 10, 10]))
        self.assertAlmostEqual(distance, 0.3)
        self.assertEqual(set(pair), {0, 1})

    def test_bonded_audit_uses_source_mapping_and_detects_changes(self):
        system = mm.System()
        for _ in range(3):
            system.addParticle(12)
        force = mm.HarmonicBondForce()
        force.addBond(0, 1, 0.1 * unit.nanometer, 100 * unit.kilojoule_per_mole/unit.nanometer**2)
        force.addBond(1, 2, 0.2 * unit.nanometer, 200 * unit.kilojoule_per_mole/unit.nanometer**2)
        system.addForce(force)
        only_first = bonded(system, {0: 0, 1: 1})
        self.assertEqual(len(only_first), 1)
        force.setBondParameters(0, 0, 1, 0.1, 101)
        self.assertNotEqual(only_first, bonded(system, {0: 0, 1: 1}))

    def test_measurement_records_success_and_timeout(self):
        script = Path(__file__).with_name('measure_smoke_command.py')
        with tempfile.TemporaryDirectory() as tmp:
            for label, command, expected in [('ok', 'print(1)', False),
                                              ('timeout', 'import time; time.sleep(5)', True)]:
                paths = [str(Path(tmp)/f'{label}-{name}') for name in ('report', 'out', 'err')]
                result = subprocess.run([sys.executable, str(script), '--report', paths[0], '--stdout', paths[1],
                                         '--stderr', paths[2], '--timeout-seconds', '0.3', '--',
                                         sys.executable, '-c', command], capture_output=True)
                report = json.loads(Path(paths[0]).read_text())
                self.assertEqual(report['timed_out'], expected)
                self.assertEqual(result.returncode == 0, not expected)
                self.assertGreater(report['max_child_rss_kib_linux'], 0)


if __name__ == '__main__':
    unittest.main()
