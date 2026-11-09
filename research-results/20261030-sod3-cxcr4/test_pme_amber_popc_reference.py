"""Checks invalid outputs and force mismatches in the POPC comparator."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from validate_pme_amber_popc_reference import force_check, parse_output


class PopcChecks(unittest.TestCase):
    def test_detects_nonfinite_force_and_single_bad_component(self):
        reference = np.zeros((8273, 3))
        self.assertTrue(force_check(reference, reference)['passed'])
        wrong = reference.copy()
        wrong[8272, 2] = .02
        check = force_check(wrong, reference)
        self.assertEqual(check['components_over_limit'], 1)
        self.assertEqual(check['max_error_atom_zero_based'], 8272)
        wrong[0, 0] = np.nan
        with self.assertRaises(ValueError):
            force_check(wrong, reference)

    def test_output_requires_every_labeled_force_and_virial(self):
        good = 'energy 1\n' + 'force 1 2 3\n'*8273 + 'virial 1 2 3\n'*3
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'output'
            path.write_text(good)
            energy, forces = parse_output(path)
            self.assertEqual(energy, 1.)
            self.assertEqual(forces.shape, (8273, 3))
            for bad in (good.replace('force 1 2 3\n', '', 1),
                        good.replace('energy 1', 'energy nan'),
                        good.replace('virial 1 2 3', 'force 1 2 3', 1)):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    parse_output(path)


if __name__ == '__main__':
    unittest.main()
