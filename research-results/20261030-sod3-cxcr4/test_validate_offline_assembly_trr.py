"""Checks for the independent version-3 recorded-trajectory comparator."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

import validate_offline_assembly_trr as reference


def synthetic_dump():
    sections = []
    for frame in range(reference.FRAMES):
        lines = [f"test.trr frame {frame}:",
                 f"   natoms=4 step={frame + 1} time={(frame + 1) * 0.0001:.8e} lambda=0",
                 "   box (3x3):"]
        for i in range(3):
            values = [3.0 if i == j else 0.0 for j in range(3)]
            lines.append(f"      box[{i:5d}]={{" + ", ".join(f"{v: .5e}" for v in values) + "}")
        lines.append("   x (4x3):")
        for i in range(4):
            values = [0.1 * i, 0.2 * i, 0.3 * i]
            lines.append(f"      x[{i:5d}]={{" + ", ".join(f"{v: .5e}" for v in values) + "}")
        sections.append("\n".join(lines) + "\n")
    return "".join(sections)


def synthetic_report():
    lines = ["# step time_ps rg rmsd"]
    lines.extend(f"{i} {i * 0.0001:.8f} 1.00000000 0.00000000" for i in range(1, reference.FRAMES + 1))
    lines.extend(["# rmsf rmsf selection assembly", "# index atom residue residue_number rmsf_A"])
    lines.extend(f"{i} CT 0 0.00000000" for i in range(4))
    lines.extend(["# blocks", "# gumol analysis end"])
    return "\n".join(lines) + "\n"


class RecordedAssemblyReferenceTests(unittest.TestCase):
    def test_dump_parser_rejects_bad_counts_precision_and_times(self):
        dump = synthetic_dump()
        steps, times, cells, frames, precision = reference.read_dump(dump)
        self.assertEqual(frames.shape, (20, 4, 3))
        self.assertEqual(cells.shape, (20, 3, 3))
        self.assertEqual(steps.tolist(), list(range(1, 21)))
        self.assertEqual(precision, "six significant decimal digits in nm")
        self.assertAlmostEqual(times[-1], 0.002)
        for broken in [
            dump.replace("natoms=4", "natoms=3", 1),
            dump.replace("x[    1]", "x[    0]", 1),
            dump.replace("1.00000e-01", "1.0000e-01", 1),
            dump.replace("time=1.00000000e-04", "time=2.00000000e-04", 1),
            dump.replace("1.00000e-01", "         nan", 1),
        ]:
            with self.assertRaises(ValueError):
                reference.read_dump(broken)

    def test_report_parser_rejects_missing_or_nonfinite_data(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "analysis.txt"
            report = synthetic_report()
            path.write_text(report)
            rows, rmsf = reference.read_report(path)
            self.assertEqual(rows.shape, (20, 4))
            self.assertEqual(rmsf.shape, (4,))
            for broken in [
                report.replace("20 0.00200000", "19 0.00200000"),
                report.replace("0 CT 0 0.00000000", "0 CT 0 nan"),
                report.replace("3 CT 0 0.00000000", "2 CT 0 0.00000000"),
                report.replace("# gumol analysis end", "# truncated"),
                report.replace("# step time_ps rg rmsd", "# step time_ps rg rmsd\n# step time_ps rg rmsd"),
            ]:
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    reference.read_report(path)

    def test_recorded_topology_reader_checks_mass_and_bonds(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            reference.make_inputs(directory)
            path = directory / "fixture.prmtop"
            masses, bonds = reference.read_topology(path)
            np.testing.assert_array_equal(masses, [12, 14, 16, 10])
            self.assertEqual(bonds, [(0, 1), (2, 3)])
            topology = path.read_text().replace("1.40000000E+01", "1.80000000E+01")
            path.write_text(topology)
            with self.assertRaisesRegex(ValueError, "topology differs"):
                reference.read_topology(path)

    def test_enumeration_reconstructs_without_mutating_input(self):
        frame = np.asarray([[14.4, 0.1, 0.2], [-14.8, 0.7, 0.3], [-14.1, 1.2, 0.1], [-13.3, 1.0, 0.6]])
        before = frame.copy()
        whole = reference.reconstruct(frame, np.asarray([30, 30, 30]), [(0, 1), (2, 3)], 2.0, (0, 2), 3.0)
        np.testing.assert_allclose(whole[:, 0], [14.4, 15.2, 15.9, 16.7], atol=1e-12)
        np.testing.assert_array_equal(frame, before)
        with self.assertRaisesRegex(ValueError, "bond image"):
            reference.reconstruct(frame, np.asarray([30, 30, 30]), [(0, 1), (2, 3)], 0.1, (0, 2), 3.0)

    def test_rigid_motion_is_removed_and_internal_motion_is_detected(self):
        base = np.asarray([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 1., 1.]])
        rotation = np.asarray([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
        moved = base @ rotation + [0.2, -0.3, 0.4]
        rmsd, rmsf, rg, _ = reference.calculate(np.asarray([base, moved]), np.asarray([30, 30, 30]), np.asarray([12, 14, 16, 10]), [(0, 1), (2, 3)])
        self.assertLess(float(np.max(rmsd)), 1e-12)
        self.assertLess(float(np.max(rmsf)), 1e-12)
        self.assertAlmostEqual(rg[0], rg[1], places=12)
        moved = base.copy()
        moved[3, 2] += 0.2
        rmsd, rmsf, rg, _ = reference.calculate(np.asarray([base, moved]), np.asarray([30, 30, 30]), np.asarray([12, 14, 16, 10]), [(0, 1), (2, 3)])
        self.assertGreater(float(rmsd[1]), 0.01)
        self.assertGreater(float(np.max(rmsf)), 0.001)
        self.assertNotAlmostEqual(rg[0], rg[1], places=4)

    def test_comparison_rejects_wrong_values_and_nonfinite_results(self):
        rows = np.zeros((20, 4))
        times = np.zeros(20)
        rmsd = np.zeros(20)
        rmsf = np.zeros(4)
        rg = np.zeros(20)
        reference.compare_values(rows, rmsf, times, rmsd, rmsf, rg)
        for column, name in [(2, "rg"), (3, "rmsd")]:
            changed = rows.copy()
            changed[3, column] = 0.001
            with self.assertRaisesRegex(ValueError, name):
                reference.compare_values(changed, rmsf, times, rmsd, rmsf, rg)
        changed = rmsf.copy()
        changed[1] = float("nan")
        with self.assertRaisesRegex(ValueError, "rmsf"):
            reference.compare_values(rows, changed, times, rmsd, rmsf, rg)
        changed = rows.copy()
        changed[3, 1] = 1e-5
        with self.assertRaisesRegex(ValueError, "time"):
            reference.compare_values(changed, rmsf, times, rmsd, rmsf, rg)


if __name__ == "__main__":
    unittest.main()
