import tempfile
import unittest
from pathlib import Path

import numpy as np
import openmm as mm

from refine_conditioned_forces import compare_components, configure_reference_pme, force_array, phase2


class ForceRefinementTests(unittest.TestCase):
    def test_component_limit_uses_the_second_array_and_preserves_the_axis(self):
        limits = {"check_absolute_kj_mol_nm": 1., "check_relative": 0.5}
        fine = np.array([[4., 2., 0.]])
        coarse = np.array([[7., 4., 1.25]])
        result = compare_components(coarse, fine, limits, "check")
        self.assertEqual(result["components"], 3)
        self.assertEqual(result["failures"], [{"atom_index_zero_based": 0, "axis": "z", "coarse": 1.25,
                                               "fine": 0., "absolute_difference": 1.25, "limit": 1.}])
        with self.assertRaisesRegex(ValueError, "invalid force pair"):
            compare_components(coarse, fine * np.nan, limits, "check")

    def test_input_digest_is_checked_before_loading_arrays(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "f.npy"
            p.write_bytes(b"invalid")
            with self.assertRaisesRegex(ValueError, "digest"):
                force_array(p, "0" * 64)
            np.save(p, np.zeros((2, 3)))
            with self.assertRaisesRegex(ValueError, "array"):
                force_array(p, phase2.sha(p))

    def test_force_and_pressure_workers_share_realized_reference_settings(self):
        system = mm.System()
        nb = mm.NonbondedForce()
        system.addForce(nb)
        for charge in (1., -1.):
            system.addParticle(1.)
            nb.addParticle(charge, 0.3, 0.)
        for grid in ((16, 20, 24), (20, 24, 28)):
            configured = configure_reference_pme(system, grid)
            ctx = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
            ctx.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(.3, 0, 0)])
            self.assertEqual(list(configured.getPMEParametersInContext(ctx)), [4.5, *grid])
            del ctx
