import unittest

import numpy as np

from check_membrane_stationarity import frozen, window_test


class MembraneWindows(unittest.TestCase):
    def setUp(self):
        self.policy = frozen()
        self.channel = "projected_box_area_per_lipid_nm2"
        rng = np.random.default_rng(4421)
        self.rows = [
            {**{name: float(rng.normal(0, margin / 100))
                for name, margin in self.policy["absolute_drift_margins"].items()},
             "phosphorus_nearer_opposite_leaflet_mean": 0}
            for _ in range(800)
        ]

    def screen(self):
        return window_test(self.rows, self.policy)["status"]

    def test_stationary(self):
        self.assertEqual(self.screen(), "within_margin")

    def test_drift(self):
        for row in self.rows[400:]:
            row[self.channel] += 0.05
        self.assertEqual(self.screen(), "drift")

    def test_boundary(self):
        difference = np.mean([r[self.channel] for r in self.rows[400:]]) - np.mean(
            [r[self.channel] for r in self.rows[:400]])
        for row in self.rows[400:]:
            row[self.channel] += 0.02 - difference
        self.assertEqual(self.screen(), "inconclusive")

    def test_constant(self):
        for row in self.rows:
            row[self.channel] = 1.
        self.assertEqual(self.screen(), "insufficient_sampling")

    def test_correlated(self):
        for i, row in enumerate(self.rows):
            row[self.channel] = np.sin(i / 70)
        self.assertEqual(self.screen(), "insufficient_sampling")

    def test_short(self):
        self.rows.pop()
        self.assertEqual(self.screen(), "insufficient_sampling")

    def test_crossing(self):
        self.rows[620]["phosphorus_nearer_opposite_leaflet_mean"] = 1
        self.assertEqual(self.screen(), "inspection_required")
        self.rows = self.rows[:621]
        self.assertEqual(self.screen(), "inspection_required")

    def test_nonfinite(self):
        self.rows[290][self.channel] = float("nan")
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.screen()


if __name__ == "__main__":
    unittest.main()
