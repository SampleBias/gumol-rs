"""Checks for periodic leaflet measurements and time-block summaries."""
import unittest

import numpy as np

from phase2_popc_reference_structure import block_stats, circular_mean, split_leaflets


class ReferenceStructureTests(unittest.TestCase):
    def test_leaflet_split_survives_periodic_boundary(self):
        z = np.r_[np.full(32, 7.9), np.full(32, 0.1), np.full(64, 4.0)]
        first, second = split_leaflets(z, 8.0)
        self.assertEqual({frozenset(first), frozenset(second)},
                         {frozenset(range(64)), frozenset(range(64, 128))})
        means = [circular_mean(z[group], 8.0) for group in (first, second)]
        separation = abs((means[1]-means[0]+4.0) % 8.0-4.0)
        self.assertAlmostEqual(separation, 4.0)

    def test_blocks_exclude_final_endpoint(self):
        values = np.r_[np.repeat(np.arange(8.), 50), 10000.]
        result = block_stats(values)
        self.assertEqual(result['block_means'], list(np.arange(8.)))
        self.assertEqual(result['mean_400_samples'], 3.5)
        self.assertEqual(result['first_200ns_mean'], 1.5)
        self.assertEqual(result['last_200ns_mean'], 5.5)

    def test_invalid_series_rejected(self):
        with self.assertRaises(ValueError):
            block_stats(np.zeros(400))


if __name__ == '__main__':
    unittest.main()
