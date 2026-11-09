"""Check periodic molecular-strain crossing and molecule reconstruction."""
import unittest

import numpy as np
from openmm import app

import audit_popc_molecular_strain as audit


class MolecularStrainAudit(unittest.TestCase):
    def test_crossing_and_periodic_images(self):
        box = np.array([3., 3., 3.])
        raw = np.array([[1., 0., 0.], [4., 0., 0.], [.9, 0., 0.]])
        shifts = np.array([[.2, 0., 0.], [3.2, 0., 0.], [.2, 0., 0.]])
        flags = audit.crossing_flags(raw, shifts, box, 0, 1e-5)
        self.assertEqual(flags.tolist(), [True, True, False])
        for d, c, result in zip(raw, shifts, flags):
            self.assertEqual(bool(result), audit.scalar_crossing(d, c, box, 0, 1e-5))

    def test_reconstructs_and_rejects_ambiguous_molecule(self):
        topology = app.Topology()
        chain = topology.addChain()
        residue = topology.addResidue('X', chain)
        first = topology.addAtom('C', app.Element.getBySymbol('C'), residue)
        second = topology.addAtom('H', app.Element.getBySymbol('H'), residue)
        topology.addBond(first, second)
        q = np.array([[2.9, 1., 1.], [.1, 1., 1.]])
        whole, center, groups = audit.molecule_images(topology, q, np.array([3., 3., 3.]), 1)
        np.testing.assert_allclose(whole[1]-whole[0], [.2, 0., 0.], atol=1e-12)
        np.testing.assert_allclose(center[0], center[1], atol=1e-12)
        self.assertEqual(groups.tolist(), [0, 0])
        q[1, 0] = 1.4
        with self.assertRaisesRegex(ValueError, 'ambiguous'):
            audit.molecule_images(topology, q, np.array([3., 3., 3.]), 1)


if __name__ == '__main__':
    unittest.main()
