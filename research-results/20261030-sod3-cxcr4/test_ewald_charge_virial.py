"""Checks for the static Ewald virial comparison helpers."""
import unittest

import numpy as np

from validate_ewald_charge_virial import pair_membership, parse_probe, strain
from validate_ewald_background_candidate import compare


class VirialHelpers(unittest.TestCase):
    def test_affine_strain_and_cutoff_membership(self):
        xyz = np.array([[1., 2., 3.], [9., 2., 3.], [21., 2., 3.]])
        box = np.array([40., 40., 40.])
        transformed, transformed_box = strain(xyz, box, 0, .01)
        np.testing.assert_allclose(transformed[:, 0], xyz[:, 0] * 1.01)
        np.testing.assert_allclose(transformed_box, [40.4, 40., 40.])
        self.assertEqual(pair_membership(xyz, box), [True, False, False])

    def test_parser_rejects_nonfinite_and_missing_rows(self):
        stdout = 'energy 1\n' + 'force 1 2 3\n' * 6 + 'virial 1 2 3\n' * 3
        stderr = 'alpha_per_angstrom 0.3 kmax 12\n'
        energy, forces, virial, alpha, kmax = parse_probe(stdout, stderr)
        self.assertEqual((energy, forces.shape, virial.shape, alpha, kmax),
                         (1., (6, 3), (3, 3), .3, 12))
        for bad in (stdout.replace('energy 1', 'energy nan'),
                    stdout.replace('force 1 2 3\n', '', 1),
                    stdout.replace('virial 1 2 3', 'force 1 2 3', 1)):
            with self.subTest(bad=bad[:40]):
                with self.assertRaises(ValueError):
                    parse_probe(bad, stderr)

    def test_reference_comparison_detects_energy_force_and_virial_errors(self):
        forces = np.zeros((6, 3))
        virial = np.zeros((3, 3))
        good = compare(0., forces, virial, 0., forces, np.zeros(3))
        self.assertTrue(all(good.values()))
        self.assertFalse(compare(.02, forces, virial, 0., forces, np.zeros(3))['energy'])
        bad_forces = forces.copy()
        bad_forces[2, 1] = .02
        self.assertFalse(compare(0., bad_forces, virial, 0., forces, np.zeros(3))['forces'])
        bad_virial = virial.copy()
        bad_virial[1, 1] = .02
        self.assertFalse(compare(0., forces, bad_virial, 0., forces, np.zeros(3))['virial_diagonal'])


if __name__ == '__main__':
    unittest.main()
