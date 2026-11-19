import copy
import unittest

import numpy as np

import phase2_validate_pressure_reference as validator


class PressureReferenceShapeTests(unittest.TestCase):
    def setUp(self):
        self.protocol = {'reference_grids': {'coarse': [10, 10, 10]}, 'strains': [1e-5, 5e-6]}
        self.data = {'atoms': 32512, 'molecules': 100, 'grid': [10, 10, 10],
                     'energy_kj_mol': 1.0, 'axes': [
                         {'axis': axis, 'molecular_kinetic_kj_mol': 1.0,
                          'estimates': [{'strain': strain, 'energy_kj_mol': [1.0, 1.1],
                                         'raw_pressure_bar': 1.0, 'pressure_bar': 1.0,
                                         'cutoff_crossing_pairs': []}
                                        for strain in self.protocol['strains']]}
                         for axis in range(3)]}
        self.forces = np.zeros((32512, 3))

    def check(self, data, forces=None):
        validator.validate_reference(data, self.forces if forces is None else forces,
                                     'popc', 'coarse', self.protocol)

    def test_complete_reference_passes(self):
        self.check(self.data)

    def test_rejects_missing_axis_strain_or_nonfinite_data(self):
        missing = copy.deepcopy(self.data)
        missing['axes'].pop()
        with self.assertRaises(ValueError):
            self.check(missing)
        wrong_type = copy.deepcopy(self.data)
        wrong_type['axes'][0]['axis'] = False
        with self.assertRaises(ValueError):
            self.check(wrong_type)
        missing = copy.deepcopy(self.data)
        missing['axes'][0]['estimates'].pop()
        with self.assertRaises(ValueError):
            self.check(missing)
        bad = copy.deepcopy(self.data)
        bad['axes'][1]['estimates'][0]['pressure_bar'] = float('nan')
        with self.assertRaises(ValueError):
            self.check(bad)
        with self.assertRaises(ValueError):
            self.check(self.data, np.zeros((2, 3)))


if __name__ == '__main__':
    unittest.main()
