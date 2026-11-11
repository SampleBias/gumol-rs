"""Cutoff controls for the independent force-route pressure reference."""
import math
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from phase2_membrane_pressure import baseline_adjustment, corrections, pair_energy, recovery_ensemble_completed, record_queue_state
from phase2_pressure_dispersion_audit import mixture_force_tail, CONVERSION
from phase2_pressure_dispersion_followup import scaled_convention_difference


class PressureCutoffTests(unittest.TestCase):
    def test_dispersion_pressure_difference_uses_inverse_volume_squared(self):
        self.assertAlmostEqual(scaled_convention_difference(-100, 10, 20), -25)
        with self.assertRaises(ValueError):
            scaled_convention_difference(1, 10, 0)

    def test_lj_tail_virial_differs_from_energy_derivative_by_cutoff_term(self):
        # One species: independently differentiate the integrated tail energy
        # and add the analytic cutoff boundary term.
        n, sigma, epsilon, cutoff, volume = 20, 0.34, 0.8, 1.0, 12.0
        a, b = 4 * epsilon * sigma**12, 4 * epsilon * sigma**6
        coefficient = 2 * math.pi * n**2 * (a / (9 * cutoff**9) - b / (3 * cutoff**3))
        h = 1e-4
        energy_pressure = -(coefficient / (volume + h) - coefficient / (volume - h)) / (2 * h)
        boundary = 2 * math.pi * n**2 * (a / cutoff**9 - b / cutoff**3) / (3 * volume**2)
        expected_bar = (energy_pressure + boundary) * CONVERSION
        self.assertAlmostEqual(mixture_force_tail({(sigma, epsilon): n}, volume, cutoff), expected_bar, places=8)

    def test_queue_transition_preserves_both_states(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            record_queue_state(output, 'queued', gate='heating and water complete')
            record_queue_state(output, 'running', queue_seconds=12.5)
            queued = json.loads((output / 'queue.json').read_text())
            running = json.loads((output / 'queue-running.json').read_text())
            self.assertEqual(queued['status'], 'queued')
            self.assertEqual(running, {'status': 'running', 'queue_seconds': 12.5})
            with self.assertRaises(FileExistsError):
                record_queue_state(output, 'running', queue_seconds=13)
            with self.assertRaises(ValueError):
                record_queue_state(output, 'finished')

    def test_recovery_gate_requires_every_successful_worker(self):
        cases = [{'timestep_fs': dt, 'replica': replica, 'status': 'completed',
                  'worker_exit_code': 0, 'worker_timed_out': False}
                 for dt in (1, 2) for replica in (1, 2, 3)]
        report = {'status': 'completed_engineering_investigation_ensemble_unresolved', 'cases': cases}
        self.assertTrue(recovery_ensemble_completed(report))
        self.assertFalse(recovery_ensemble_completed({**report, 'cases': cases[:-1]}))
        self.assertFalse(recovery_ensemble_completed({**report, 'cases': cases[:-1] + [cases[0]]}))
        for changed in ({'status': 'failed_or_incomplete'}, {'worker_exit_code': 1}, {'worker_timed_out': True}):
            self.assertFalse(recovery_ensemble_completed({**report, 'cases': [{**cases[0], **changed}, *cases[1:]]}))
        self.assertFalse(recovery_ensemble_completed({**report, 'status': 'failed_or_incomplete'}))

    def test_crossing_derivative_matches_analytic_pair_force(self):
        params = np.array([[.5, .3, .4], [-.5, .3, .4]])
        box = np.full(3, 4.)
        for r in (1-2e-6, 1+2e-6):
            for periodic in (False, True):
                with self.subTest(r=r, periodic=periodic):
                    q = np.array([[.9+4-r, .5, .5], [.9, .5, .5]]) if periodic else np.array([[0., .5, .5], [r, .5, .5]])
                    result = corrections(q, q, box, params, set(), [1e-5, 5e-6])
                    for strain in (1e-5, 5e-6):
                        plus, minus = r*(1+strain), r*(1-strain)
                        up = pair_energy(plus, .5, -.5, .3, .3, .4, .4)
                        um = pair_energy(minus, .5, -.5, .3, .3, .4, .4)
                        raw = (up if plus < 1 else 0.)-(um if minus < 1 else 0.)
                        adjustment = math.fsum(p['difference_adjustment_kj_mol'] for p in result[0, strain])
                        derivative = (raw+adjustment)/(2*strain)
                        s6 = (.3/r)**6
                        expected = (24*.4*(s6-2*s6*s6)
                                    + 138.935456*.5*-.5*(-9/math.sqrt(math.pi)*math.exp(-(4.5*r)**2)-math.erfc(4.5*r)/r)) if r < 1 else 0.
                        self.assertAlmostEqual(derivative, expected, delta=1e-8)
                        self.assertEqual(len(result[0, strain]), 1)

    def test_double_sided_crossing_is_not_lost_and_exceptions_are_excluded(self):
        q = np.array([[0., 0., 0.], [1-1e-10, 0., 0.]])
        centers = np.array([[0., 0., 0.], [0., 1., 0.]])
        params = np.array([[.5, .3, .4], [-.5, .3, .4]])
        box = np.full(3, 4.)
        result = corrections(q, centers, box, params, set(), [1e-4])
        self.assertEqual(len(result[1, 1e-4]), 1)
        self.assertTrue(all(r > 1 for r in result[1, 1e-4][0]['endpoint_nm']))
        excluded = corrections(q, centers, box, params, {(0, 1)}, [1e-4])
        self.assertTrue(all(not pairs for pairs in excluded.values()))

    def test_correction_reverses_sign_with_endpoints(self):
        for baseline in (False, True):
            for plus in (False, True):
                for minus in (False, True):
                    a = baseline_adjustment(baseline, plus, minus, -.23, -.19)
                    b = baseline_adjustment(baseline, minus, plus, -.19, -.23)
                    self.assertAlmostEqual(a, -b)


if __name__ == '__main__':
    unittest.main()
