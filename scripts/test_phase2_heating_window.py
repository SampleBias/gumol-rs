import math
import unittest

from phase2_membrane_heating import check_temperature_window


class HeatingWindowTests(unittest.TestCase):
    def setUp(self):
        self.samples = [{"step": n, "temperature_k": 300.0 + n / 1000} for n in range(10, 2001, 10)]
        series = [300.0 + n / 1000 for n in range(1501, 2001)]
        self.capture = {"schema_version": 2, "late_temperatures_k": series,
                        "late_mean_temperature_k": math.fsum(series) / 500, "temperature_screen_passed": True}

    def test_every_step_contributes_to_the_recomputed_mean(self):
        result = check_temperature_window(self.capture, self.samples)
        self.assertEqual(result["source"], "full_step_series")
        self.assertAlmostEqual(result["recomputed_mean_k"], 301.7505)
        self.capture["late_temperatures_k"][0] += 1
        with self.assertRaisesRegex(ValueError, "native mean"):
            check_temperature_window(self.capture, self.samples)

    def test_native_window_matches_sample_steps_as_well_as_mean(self):
        series = self.capture["late_temperatures_k"]
        series[9], series[10] = series[10], series[9]
        with self.assertRaisesRegex(ValueError, "ten-step log"):
            check_temperature_window(self.capture, self.samples)

    def test_partial_window_nonfinite_or_unknown_version_is_rejected(self):
        for series in (None, self.capture["late_temperatures_k"][:-1], [float("nan")] * 500):
            with self.subTest(series_length=len(series) if series else 0), self.assertRaises(ValueError):
                check_temperature_window(dict(self.capture, late_temperatures_k=series), self.samples)
        with self.assertRaisesRegex(ValueError, "version"):
            check_temperature_window(dict(self.capture, schema_version=3), self.samples)

    def test_legacy_mean_and_failed_screen(self):
        legacy = {"schema_version": 1, "late_mean_temperature_k": 290., "temperature_screen_passed": False}
        result = check_temperature_window(legacy, self.samples)
        self.assertEqual(result, {"source": "native_mean_only", "first_step": 1501, "last_step": 2000})
        with self.assertRaisesRegex(ValueError, "decision"):
            check_temperature_window(dict(legacy, temperature_screen_passed=True), self.samples)
        with self.assertRaisesRegex(ValueError, "reordered"):
            check_temperature_window(legacy, self.samples[1:])
