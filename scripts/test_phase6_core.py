import json
import os
from pathlib import Path
import struct
import subprocess
import tarfile
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
READER = Path(os.environ.get("PHASE6_READER", ROOT/"target/release/examples/study_core_rmsd")).resolve()
WORKER = Path(os.environ.get("PHASE5_WORKER", ROOT/"target/release/examples/study_segment")).resolve()


def write_frame(path, xyz, step, box, time=None):
    count = len(xyz)
    header = struct.pack(">3i",1993,13,12) + b"GMX_trn_file"
    header += struct.pack(">13i",0,0,36,0,0,0,0,12*count,12*count,0,count,step,0)
    with path.open("wb") as stream:
        stream.write(header + struct.pack(">2f", step/1000 if time is None else time, 0))
        stream.write(np.asarray(box/10,dtype=">f4").tobytes())
        stream.write(np.asarray(xyz/10,dtype=">f4").tobytes())
        stream.write(bytes(12*count))


class CoordinateTests(unittest.TestCase):
    def test_reference_crosses_segment_and_periodic_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, last = (Path(tmp)/n for n in ("first","last"))
            first.mkdir()
            last.mkdir()
            with tarfile.open(ROOT/"tests/data/phase5-recovery/water.tar.xz") as archive:
                for name, target in (("water.inpcrd","system.inpcrd"),("tip3p.prmtop","system.prmtop")):
                    (first/target).write_bytes(archive.extractfile(name).read())
            (first/"selections").write_text("1\n2\n3\n")
            (first/"attempt.json").write_text('{"start":0,"end":1}')
            (last/"attempt.json").write_text('{"start":1,"end":2}')
            lines = (first/"system.inpcrd").read_text().splitlines()
            atoms = int(lines[1].split()[0])
            numbers = [float(line[i:i+12]) for line in lines[2:] for i in range(0,len(line),12) if line[i:i+12].strip()]
            coords = np.array(numbers[:atoms*3]).reshape(-1,3)
            box = np.diag(numbers[-6:-3])
            write_frame(first/"segment.trr", coords, 1, box)
            coords[1,0] += .05
            write_frame(last/"segment.trr", coords, 2, box)
            def run():
                return subprocess.run([READER,"1","1",first,last],capture_output=True,text=True)
            control = run()
            self.assertEqual(control.returncode, 0, control.stderr)
            value = json.loads(control.stdout)["frames"][1]["rmsd_angstrom"]
            self.assertGreater(value, .001)
            coords[1,0] += box[0,0]
            write_frame(last/"segment.trr", coords, 2, box)
            wrapped = run()
            self.assertEqual(wrapped.returncode, 0, wrapped.stderr)
            self.assertAlmostEqual(json.loads(wrapped.stdout)["frames"][1]["rmsd_angstrom"], value, places=5)
            for step, time, delta in ((1,.002,0.),(2,.004,0.),(2,.002,.1)):
                changed = box.copy()
                changed[0,1] += delta
                write_frame(last/"segment.trr", coords, step, changed, time)
                self.assertNotEqual(run().returncode, 0)
            changed = box.copy()
            changed[0,0] += .1
            write_frame(last/"segment.trr", coords, 2, changed)
            self.assertNotEqual(run().returncode, 0)

    def test_segment_readback_requires_an_orthorhombic_cell(self):
        with tempfile.TemporaryDirectory() as tmp:
            trr = Path(tmp)/"segment.trr"
            box = np.diag([32., 33., 34.])
            for shear, valid in ((0., True), (.1, False)):
                box[0,1] = shear
                write_frame(trr, np.zeros((3,3)), 1, box)
                proc = subprocess.run([WORKER, "frames", trr, "0", "1", "1", "3"], capture_output=True)
                self.assertEqual(proc.returncode == 0, valid, proc.stderr)
                if not valid:
                    self.assertIn(b"orthorhombic", proc.stderr)


if __name__ == "__main__":
    unittest.main()
