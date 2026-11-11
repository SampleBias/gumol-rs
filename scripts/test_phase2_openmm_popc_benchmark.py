"""Checks for the benchmark's independent periodic constraint measurements."""
import unittest
import numpy as np

from phase2_openmm_popc_benchmark import constraint_error


class BenchmarkConstraintTests(unittest.TestCase):
    def test_periodic_distance_and_perturbation(self):
        box = np.array([4.0, 4.0, 4.0])
        positions = np.array([[3.95, 1.0, 1.0], [0.05, 1.0, 1.0]])
        indices = np.array([[0, 1]])
        targets = np.array([0.1])
        self.assertAlmostEqual(constraint_error(positions, box, indices, targets), 0.0)
        positions[1, 0] += 0.01
        self.assertAlmostEqual(constraint_error(positions, box, indices, targets), 0.1)


if __name__ == '__main__':
    unittest.main()
