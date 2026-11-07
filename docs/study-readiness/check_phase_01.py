#!/usr/bin/env python3
"""Check Phase 1 draft matrix and arithmetic; not a study analysis implementation."""

import csv
from fractions import Fraction
import hashlib
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
PANEL = {
    ("SOD3", "reference"): "reference", ("SOD3", "C195S"): "candidate",
    ("SOD3", "R213G"): "candidate", ("SOD3", "N180A_R186A"): "control",
    ("CXCR4", "reference"): "reference", ("CXCR4", "R334X"): "candidate",
    ("CXCR4", "E343K"): "candidate", ("CXCR4", "E343D"): "comparator",
}
PILOT = {("SOD3", "reference"), ("SOD3", "C195S"),
         ("CXCR4", "reference"), ("CXCR4", "E343D")}
TEMPERATURES = ("310.15", "330.00")


def seed_for(row, stream, counter):
    fields = ("gumol-sod3-cxcr4-v0.1", row["stage"], row["protein"], row["construct"],
              row["temperature_K"], row["replicate"], stream, str(counter))
    digest = hashlib.sha256("|".join(fields).encode("ascii")).digest()
    return 1 + int.from_bytes(digest, "big") % 2147483646


def mean(values):
    return sum(values, Fraction(0)) / len(values)


def sample_variance(values):
    center = mean(values)
    return sum(((value - center) ** 2 for value in values), Fraction(0)) / (len(values) - 1)


def holm_two(p1, p2):
    ordered = sorted(((p1, 0), (p2, 1)))
    first = min(Fraction(1), 2 * ordered[0][0])
    second = min(Fraction(1), max(first, ordered[1][0]))
    adjusted = [None, None]
    adjusted[ordered[0][1]], adjusted[ordered[1][1]] = first, second
    return adjusted


class Phase01DraftChecks(unittest.TestCase):
    def test_matrix_and_seed_recipe(self):
        with (HERE / "study-matrix-v0.1.csv").open(newline="") as file:
            rows = list(csv.DictReader(file))
        expected = set()
        for stage, panel, n in (("pilot", PILOT, 2), ("screen", set(PANEL), 5)):
            for protein, construct in panel:
                for temperature in TEMPERATURES:
                    for replicate in range(1, n + 1):
                        expected.add((stage, protein, construct, temperature, str(replicate)))
        seen, actual = set(), set()
        for row in rows:
            name = (row["stage"], row["protein"], row["construct"], row["temperature_K"], row["replicate"])
            self.assertNotIn(name, actual)
            actual.add(name)
            self.assertEqual(row["role"], PANEL[(row["protein"], row["construct"])])
            self.assertEqual(row["duration_ns"], "1" if row["stage"] == "pilot" else "20")
            for stream in ("velocity", "thermostat"):
                counter = int(row[stream + "_counter"])
                self.assertGreaterEqual(counter, 0)
                for prior in range(counter):
                    self.assertIn(seed_for(row, stream, prior), seen)
                seed = int(row[stream + "_seed"])
                self.assertEqual(seed, seed_for(row, stream, counter))
                self.assertNotIn(seed, seen)
                seen.add(seed)
        self.assertEqual(actual, expected)
        self.assertEqual(len(rows), 96)
        self.assertEqual(len(seen), 192)

    def test_frame_grid_and_half_open_blocks(self):
        grid = [Fraction(index, 100) for index in range(1, 2001)]
        self.assertEqual(grid[0], Fraction(1, 100))
        self.assertEqual(grid[-1], 20)
        self.assertEqual(len([t for t in grid if 0 < t <= 1]), 100)
        for start in (0, 4, 8, 12, 16):
            block = [t for t in grid if start < t <= start + 4]
            self.assertEqual(len(block), 400)
            self.assertEqual(block[0], start + Fraction(1, 100))
            self.assertEqual(block[-1], start + 4)
        self.assertEqual(Fraction(10_000, 2), 5000)  # 10 ps / 2 fs

    def test_welch_contrast_rational_example(self):
        # Contrived groups give known sample variances; not simulated data.
        offsets = (4, 1, 2, 0)  # candidate hot/base, reference hot/base
        groups = [[Fraction(x + offset) for x in (-2, -1, 0, 1, 2)] for offset in offsets]
        means = [mean(group) for group in groups]
        self.assertEqual(means[0] - means[1] - means[2] + means[3], 1)
        self.assertTrue(all(sample_variance(group) == Fraction(5, 2) for group in groups))
        terms = [sample_variance(group) / len(group) for group in groups]
        variance = sum(terms)
        degrees = variance ** 2 / sum(term ** 2 / (len(group) - 1) for term, group in zip(terms, groups))
        self.assertEqual(variance, 2)
        self.assertEqual(degrees, 16)
        self.assertEqual(Fraction(1, 1) / variance, Fraction(1, 2))  # squared t

    def test_holm_two_keeps_order_and_monotonic_adjustment(self):
        self.assertEqual(holm_two(Fraction(1, 100), Fraction(4, 100)), [Fraction(2, 100), Fraction(4, 100)])
        self.assertEqual(holm_two(Fraction(4, 100), Fraction(1, 100)), [Fraction(4, 100), Fraction(2, 100)])
        self.assertEqual(holm_two(Fraction(3, 100), Fraction(4, 100)), [Fraction(6, 100), Fraction(6, 100)])


if __name__ == "__main__":
    unittest.main()
