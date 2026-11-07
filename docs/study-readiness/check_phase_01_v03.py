#!/usr/bin/env python3
"""Check arithmetic in a proposed criteria document; not a simulation validator."""

import csv
from decimal import Decimal
import hashlib
from math import sqrt
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
D = Decimal


def bootstrap_seed(family, candidate):
    key = f"gumol-bootstrap-v0.3|{family}|{candidate}".encode("ascii")
    return 1 + int.from_bytes(hashlib.sha256(key).digest(), "big") % 2147483646


def force_screen(actual, reference):
    return abs(actual - reference) <= D("0.01") + D("0.0001") * abs(reference)


def energy_screen(actual_delta, reference_delta):
    return abs(actual_delta - reference_delta) <= D("0.01") + D("0.00001") * abs(reference_delta)


def consecutive_above(values, limit, needed):
    count = 0
    for value in values:
        count = count + 1 if value > limit else 0
        if count >= needed:
            return True
    return False


class Phase01V03Checks(unittest.TestCase):
    def test_force_and_energy_bounds_and_units(self):
        self.assertTrue(force_screen(D("100.020000"), D("100")))
        self.assertFalse(force_screen(D("100.020001"), D("100")))
        self.assertTrue(force_screen(D("0.01"), D("0")))
        self.assertFalse(force_screen(D("0.010001"), D("0")))
        self.assertTrue(energy_screen(D("1.01001"), D("1")))
        self.assertFalse(energy_screen(D("1.01002"), D("1")))
        self.assertEqual(D("0.01"), D("1e-2"))  # ps

    def test_popc_area_and_interval_example(self):
        # Synthetic square 64 Å by 64 Å bilayer with 128 lipids.
        area = 2 * 64 * 64 / 128
        self.assertEqual(area, 64)
        means = [62, 63, 64, 65, 66]
        center = sum(means) / len(means)
        sample_variance = sum((x - center) ** 2 for x in means) / (len(means) - 1)
        # Tabulated t(0.975, 4) ~ 2.776; not a t-distribution implementation.
        half_width = 2.776 * sqrt(sample_variance / len(means))
        self.assertLess(half_width, 2)
        self.assertGreater(center - half_width, 60)
        self.assertLess(center + half_width, 73)
        self.assertEqual(5 * 50, 250)

    def test_stop_flags_do_not_count_nonconsecutive_samples(self):
        self.assertFalse(consecutive_above([D("0.31")] * 4, D("0.30"), 5))
        self.assertTrue(consecutive_above([D("0.31")] * 5, D("0.30"), 5))
        self.assertFalse(consecutive_above([D("0.31")] * 4 + [D("0.30")] + [D("0.31")] * 4, D("0.30"), 5))
        self.assertTrue(consecutive_above([D("5.01"), D("5.01")], D("5"), 2))
        self.assertFalse(consecutive_above([D("5.01"), D("5.00"), D("5.01")], D("5"), 2))

    def test_bootstrap_seeds_and_planned_cost_arithmetic(self):
        expected = {("SOD3", "C195S"): 1628409888, ("SOD3", "R213G"): 476094568,
                    ("CXCR4", "R334X"): 1778021640, ("CXCR4", "E343K"): 1263237101}
        self.assertEqual({key: bootstrap_seed(*key) for key in expected}, expected)
        with (HERE / "study-matrix-v0.1.csv").open(newline="") as file:
            used = {int(row[key]) for row in csv.DictReader(file) for key in ("velocity_seed", "thermostat_seed")}
        self.assertEqual(len(used), 192)
        self.assertTrue(set(expected.values()).isdisjoint(used))
        self.assertEqual(len(set(expected.values())), 4)
        self.assertEqual(80 * 20, 1600)
        self.assertEqual(2 * 2 * 5 * 80, 1600)
        self.assertEqual(1600 + 1600, 3200)
        self.assertEqual(D("0.01") * 4, D("0.04"))


if __name__ == "__main__":
    unittest.main()
