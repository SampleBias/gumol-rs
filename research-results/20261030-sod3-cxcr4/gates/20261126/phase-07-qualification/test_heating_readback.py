from pathlib import Path
import tarfile
import tempfile
import unittest
import numpy as np

from check_heating import audit_archive, frame_readback, unpack_return


class FrameTests(unittest.TestCase):
    def setUp(self):
        self.masses = np.array([2., 3.])
        self.box = np.array([3., 4., 5.])
        self.sample = {"volume_nm3": 60., "temperature_k": 8., "kinetic_kj_mol": 4.}
        self.frame = {"schema_version": 1, "kind": "geometry-frame-not-restart", "step": 2000,
                      "temperature_k": 8., "positions_nm": [[0., 0., 0.], [1., 1., 1.]],
                      "velocities_nm_ps": [[0., 2., 0.], [0., 0., 0.]], "box_nm": self.box}

    def read(self, **changes):
        return frame_readback(dict(self.frame, **changes), 2000, self.sample, self.masses, self.box, 1.)

    def test_mass_weighted_velocity_readback(self):
        _, _, endpoint = self.read()
        self.assertEqual(endpoint["kinetic_kj_mol"], 4.)
        self.assertEqual(endpoint["temperature_k"], 8.)
        with self.assertRaisesRegex(ValueError, "velocities"):
            self.read(velocities_nm_ps=[[0., 0., 0.], [0., 2., 0.]])

    def test_fixed_axes_and_frame_identity(self):
        with self.assertRaisesRegex(ValueError, "fixed-cell"):
            self.read(box_nm=[4., 3., 5.])
        with self.assertRaisesRegex(ValueError, "wrong heating frame"):
            self.read(step=1000)


class ReturnTests(unittest.TestCase):
    def test_only_the_complete_regular_file_inventory_is_accepted(self):
        for names, kind, reason in ((["heating/capture.json"], tarfile.REGTYPE, "incomplete"),
                                    (["heating/capture.json"] * 2, tarfile.REGTYPE, "repeated"),
                                    (["heating/../escape"], tarfile.REGTYPE, "unexpected"),
                                    (["heating/capture.json"], tarfile.SYMTYPE, "unexpected")):
            with self.subTest(names=names, kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                archive = root / "return.tar.gz"
                with tarfile.open(archive, "w:gz") as package:
                    for name in names:
                        member = tarfile.TarInfo(name)
                        member.type = kind
                        if kind == tarfile.SYMTYPE:
                            member.linkname = "other"
                        package.addfile(member)
                with self.assertRaisesRegex(ValueError, reason):
                    unpack_return(archive, root)
                self.assertFalse((root / "escape").exists())

    def test_wrong_archive_pin_stops_before_decoding(self):
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "invalid.tar.gz"
            archive.write_bytes(b"invalid")
            with self.assertRaisesRegex(ValueError, "checksum"):
                audit_archive(Path(tmp), archive, "0" * 64)
