import csv
import io
import struct
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import phase8_cxcr4_readout as readout
from test_phase6_core import write_frame


class RehearsalReadoutTests(unittest.TestCase):
    def test_proper_rotation_and_reflection(self):
        a = np.array([[0.,0.,0.], [2.,0.,0.], [0.,3.,0.], [0.,0.,4.]])
        self.assertLess(readout.svd_rmsd(a, a[:, [1, 2, 0]] + 5), 1e-12)
        self.assertGreater(readout.svd_rmsd(a, a * [-1, 1, 1]), 0.5)

    def test_periodic_image_clock_and_extra_frames(self):
        xyz = np.array([[19., 5., 3.], [1., 5., 3.], [19., 7., 3.]])
        with tempfile.TemporaryDirectory() as tmp, patch.object(readout, "ATOMS", 3):
            trr = Path(tmp) / "segment.trr"
            write_frame(trr, xyz, 2, np.diag([20., 20., 20.]), time=0.004)
            def decode():
                return list(readout.trr_core(trr, [2], [0, 1, 2]))
            np.testing.assert_allclose(decode()[0][2], [[0,0,0],[2,0,0],[0,2,0]], atol=1e-6)
            original = trr.read_bytes()
            trr.write_bytes(original * 2)
            with self.assertRaisesRegex(ValueError, "extra TRR frame"):
                decode()
            changed = bytearray(original)
            struct.pack_into(">f", changed, 76, 0.008)
            trr.write_bytes(changed)
            with self.assertRaisesRegex(ValueError, "clock"):
                decode()
            trr.write_bytes(original[:-1])
            with self.assertRaisesRegex(ValueError, "invalid native TRR"):
                decode()

    def test_rehearsal_label_on_every_csv_row(self):
        result = dict(cell=readout.CELL, evidence=readout.EVIDENCE, custody_sha256="a"*64,
                      frames=[dict(step=2, time_ps=.004, rmsd_angstrom=.0)], mean_angstrom=.0)
        rows = list(csv.DictReader(io.StringIO(readout.csv_table(result))))
        self.assertEqual([r["statistic"] for r in rows], ["frame", "mean"])
        self.assertTrue(all(r["screen_eligible"] == "false" and r["evidence"] == readout.EVIDENCE
                            and r["custody_sha256"] == "a"*64 for r in rows))

    def test_external_pin_checked_before_reading_backup(self):
        with tempfile.TemporaryDirectory() as tmp:
            receipt = Path(tmp) / "custody.json"
            receipt.write_text("{}")
            with self.assertRaisesRegex(ValueError, "custody digest"):
                readout.replay(Path(tmp)/"missing", receipt, "0"*64, Path(tmp))
