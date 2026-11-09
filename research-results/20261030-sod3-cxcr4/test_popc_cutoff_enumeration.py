"""Checks for the independent scalar cutoff energy implementation."""
import unittest

import audit_popc_cutoff_enumeration as audit
import validate_ewald_lj_baseline_correction as correction


class ExhaustiveCutoffAudit(unittest.TestCase):
    def test_scalar_energy_matches_independent_pair_reference(self):
        args = (1.00001, .4, -.7, .28, .32, .5, .8)
        self.assertAlmostEqual(audit.scalar_pair_energy(*args), correction.pair_energy(*args), places=14)

    def test_noninteracting_pair_has_zero_energy(self):
        self.assertEqual(audit.scalar_pair_energy(1., 0., 0., .3, .3, 0., .4), 0.)


if __name__ == '__main__':
    unittest.main()
