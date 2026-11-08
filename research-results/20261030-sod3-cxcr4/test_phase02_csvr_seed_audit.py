"""Check the post-hoc seed-order and deterministic-rerun audit guards."""
import unittest
import numpy as np
import audit_phase02_csvr_seed_order as ordering
import audit_phase02_csvr_seed_repro as reproducibility


class CsvrSeedAuditTests(unittest.TestCase):
    def test_seed_moments_and_invalid_series(self):
        x=np.arange(128,dtype=float)
        result=ordering.moments(x)
        self.assertEqual(result['block_means'],[31.5,95.5])
        self.assertAlmostEqual(result['mean'],63.5)
        self.assertAlmostEqual(result['lag1_correlation'],1.)
        with self.assertRaises(ValueError):ordering.moments(np.ones(128))
        x[5]=float('nan')
        with self.assertRaises(ValueError):ordering.moments(x)

    def test_rerun_difference_detects_corruption(self):
        a={'velocities_nm_ps':np.zeros((3,4,3)),'pressure_bar':np.eye(3)}
        b={k:v.copy() for k,v in a.items()}
        self.assertEqual(reproducibility.difference(a,b)['status'],'passed')
        b['velocities_nm_ps'][2,0,0]=1e-3
        self.assertEqual(reproducibility.difference(a,b)['status'],'failed')
        b['velocities_nm_ps'][2,0,0]=float('nan')
        with self.assertRaises(ValueError):reproducibility.difference(a,b)
        with self.assertRaises(ValueError):reproducibility.difference(a,{'pressure_bar':np.eye(3)})


if __name__=='__main__':unittest.main()
