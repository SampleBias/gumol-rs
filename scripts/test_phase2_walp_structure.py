import unittest

import numpy as np

import phase2_walp_structure as walp


class WalpStructureTests(unittest.TestCase):
    def test_dihedral_has_expected_sign_and_periodic_invariance(self):
        points = np.array([[0., 1., 0.], [0., 0., 0.], [1., 0., 0.], [1., 0., 1.]])
        box = np.array([10., 10., 10.])
        self.assertAlmostEqual(walp.dihedral(points, box), 90.)
        points[0] += box
        points[3] -= box
        self.assertAlmostEqual(walp.dihedral(points, box), 90.)

    def test_peptide_observables_ignore_individual_periodic_images(self):
        positions, peptide = [], []
        for i, name in enumerate(walp.SEQUENCE):
            ca = np.array([1., 1., 1.+.35*i])
            atoms = {}
            for atom, shift in [('N', [-.1, .02, -.1]), ('CA', [0., 0., 0.]),
                                ('C', [.1, .05, .1])]:
                atoms[atom] = len(positions)
                positions.append(ca+shift)
            if name == 'TRP':
                atoms['NE1'] = len(positions)
                positions.append(ca+[.1, .2, .05])
            peptide.append(atoms)
        phosphorus = np.array([len(positions)+i for i in range(4)])
        positions.extend([[2., 2., 1.], [3., 3., 1.1], [2., 2., 9.], [3., 3., 9.1]])
        q, box = np.asarray(positions), np.array([10., 10., 10.])
        leaflets = (np.array([0, 1]), np.array([2, 3]))
        frame = {'step': 0, 'time_ps': 0., 'positions_nm': q, 'box_nm': box}
        first = walp.measure(frame, peptide, phosphorus, leaflets)
        self.assertAlmostEqual(first['helix_axis_tilt_deg'], 0.)
        frame['positions_nm'] = np.mod(q+np.array([20., -10., 10.]), box)
        second = walp.measure(frame, peptide, phosphorus, leaflets)
        for key in first:
            self.assertAlmostEqual(first[key], second[key], places=8, msg=key)

    def test_rejects_broken_ca_chain(self):
        peptide = [{'CA': i, 'N': i, 'C': i} for i in range(23)]
        frame = {'positions_nm': np.zeros((27, 3)), 'box_nm': [10., 10., 10.]}
        with self.assertRaisesRegex(ValueError, 'CA distances'):
            walp.measure(frame, peptide, np.array([23, 24, 25, 26]),
                         (np.array([0, 1]), np.array([2, 3])))


if __name__ == '__main__':
    unittest.main()
