"""Tests for the recorded multiselection trajectory comparator."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

import validate_multiselection_offline_trr as reference


def g96_text():
    frames = []
    for index in range(reference.FRAMES):
        rows = ["TIMESTEP", f"{index + 1} {(index + 1) * 0.0001:.6f}", "END", "POSITIONRED"]
        rows.extend(" ".join(f"{v:.9f}" for v in (i * 0.01, 0.1, 0.2)) for i in range(6))
        rows.extend(["END", "BOX", "3.0 3.0 3.0 0 0 0 0 0 0", "END"])
        frames.extend(rows)
    return "\n".join(frames) + "\n"


def report_text():
    names = [f"{name}_{kind}" for name in reference.SELECTIONS for kind in ("rg", "rmsd")]
    rows = ["# step time_ps " + " ".join(names)]
    rows.extend(f"{i} {i * 0.0001:.8f} " + " ".join("0.00000000" for _ in names) for i in range(1, 21))
    for name, indices in reference.SELECTIONS.items():
        rows.extend([f"# rmsf {name}_rmsf selection {name}", "# index atom residue residue_number rmsf_A"])
        rows.extend(f"{index} CT 0 0.00000000" for index in indices)
    rows.extend(["# blocks", "# gumol analysis end"])
    return "\n".join(rows) + "\n"


class MultiselectionReferenceTests(unittest.TestCase):
    def test_input_topology_and_policy(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)
            reference.make_inputs(path, 30)
            masses, bonds = reference.read_topology(path / "fixture.prmtop")
            np.testing.assert_array_equal(masses, reference.MASSES)
            self.assertEqual(bonds, reference.BONDS)
            self.assertIn("init = '30 K', seed = 11", (path / "run.toml").read_text())
            self.assertEqual(len(reference.policy_value()["links"]), 2)
            text = (path / "fixture.prmtop").read_text().replace("1.40000000E+01", "1.80000000E+01")
            (path / "fixture.prmtop").write_text(text)
            with self.assertRaisesRegex(ValueError, "masses or bonds"):
                reference.read_topology(path / "fixture.prmtop")

    def test_decoder_rejects_wrong_order_precision_and_cell(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "decoded.g96"
            text = g96_text()
            path.write_text(text)
            steps, times, frames = reference.read_g96(path)
            self.assertEqual(frames.shape, (20, 6, 3))
            self.assertEqual(steps.tolist(), list(range(1, 21)))
            self.assertAlmostEqual(times[-1], 0.002)
            for broken in (text.replace("1 0.000100", "2 0.000100", 1),
                           text.replace("0.010000000", "0.01000000", 1),
                           text.replace("3.0 3.0 3.0", "3.1 3.0 3.0", 1),
                           text.replace("0.010000000", "nan", 1)):
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    reference.read_g96(path)

    def test_report_checks_all_named_sections_and_indices(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "report"
            text = report_text()
            path.write_text(text)
            data, rmsf = reference.read_report(path)
            self.assertEqual(data.shape, (20, 8))
            self.assertEqual(list(rmsf), list(reference.SELECTIONS))
            for broken in (text.replace("20 0.00200000", "19 0.00200000"),
                           text.replace("# rmsf mixed_rmsf selection mixed", "# rmsf mixed_rmsf selection core"),
                           text.replace("5 CT 0 0.00000000", "4 CT 0 0.00000000", 1),
                           text.replace("0 CT 0 0.00000000", "0 CT 0 nan", 1),
                           text.replace("# gumol analysis end", "# truncated")):
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    reference.read_report(path)

    def test_enumeration_reconstructs_three_boundary_components(self):
        frame = np.asarray([[14.4, .1, .2], [-14.8, .7, .3], [-14.1, 1.2, .1], [-13.3, 1., .6], [14.8, -1.1, .6], [-14.7, -1.2, 1.2]])
        before = frame.copy()
        whole = reference.reconstruct(frame, np.asarray([30.] * 3))
        np.testing.assert_allclose(whole[:, 0], [14.4, 15.2, 15.9, 16.7, 14.8, 15.3], atol=1e-12)
        np.testing.assert_array_equal(frame, before)
        broken = frame.copy()
        broken[1] = [0., 10., 10.]
        with self.assertRaisesRegex(ValueError, "bond image"):
            reference.reconstruct(broken, np.asarray([30.] * 3))

    def test_selections_fit_independently_and_resolve_internal_motion(self):
        base = np.asarray([[14.4, .1, .2], [15.2, .7, .3], [15.9, 1.2, .1], [16.7, 1., .6], [14.8, -1.1, .6], [15.3, -1.2, 1.2]])
        rotation = np.asarray([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
        rigid = np.asarray([base, base @ rotation + [2., 3., 4.]])
        masses = np.asarray(reference.MASSES)
        for indices in reference.SELECTIONS.values():
            result = reference.calculate(rigid, masses, indices)
            self.assertLess(result["rmsd"].max(), 1e-12)
            self.assertLess(result["rmsf"].max(), 1e-12)
            self.assertAlmostEqual(result["rg"][0], result["rg"][1], places=12)
        changed = base.copy()
        changed[5, 2] += 0.1
        moving = np.asarray([base, changed])
        self.assertLess(reference.calculate(moving, masses, reference.SELECTIONS["core"])["rmsd"].max(), 1e-12)
        self.assertGreater(reference.calculate(moving, masses, reference.SELECTIONS["mixed"])["rmsd"].max(), 1e-3)


if __name__ == "__main__":
    unittest.main()
