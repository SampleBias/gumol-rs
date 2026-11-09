"""Check accuracy-dependent direct-space pair corrections."""
import unittest

import validate_ewald_lj_baseline_correction as baseline
import validate_popc_pressure_ewald_convergence as convergence


class EwaldPressureConvergence(unittest.TestCase):
    def test_tight_accuracy_matches_validated_pair_correction(self):
        pair = (1.00001, .4, -.7, .28, .32, .5, .8)
        self.assertAlmostEqual(convergence.pair_energy(*pair, 1e-10), baseline.pair_energy(*pair), places=14)

    def test_accuracy_changes_electrostatic_tail(self):
        pair = (1., .5, -.5, .3, .3, .4, .4)
        self.assertNotEqual(convergence.pair_energy(*pair, 1e-9), convergence.pair_energy(*pair, 1e-10))
        with self.assertRaises(ValueError):
            convergence.pair_energy(*pair, 0.)


if __name__ == '__main__':
    unittest.main()
