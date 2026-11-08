"""Checks for targeted unpaired-ensemble confidence and comparison guards."""
import copy
import math
import unittest

import numpy as np
import validate_phase02_csvr_targeted as audit


def sample():
    return {'positions_nm':np.zeros((3,4,3)), 'velocities_nm_ps':np.zeros((3,4,3)),
            'forces_kj_mol_nm':np.zeros((3,4,3)), 'box_nm':np.full((3,3),3.),
            'pressure_bar':np.zeros((3,3,3)), 'kinetic_kj_mol':np.zeros(3)}


class CsvrTargetedTests(unittest.TestCase):
    def test_targeted_interval_pass_inconclusive_and_unpaired_order(self):
        rng=np.random.default_rng(9072);g=[];r=[]
        for _ in range(512):
            a=sample();b=sample();a['velocities_nm_ps'][2]=rng.normal(0,.03,(4,3));b['velocities_nm_ps'][2]=rng.normal(0,.03,(4,3));g.append(a);r.append(b)
        result=audit.targeted_intervals(g,r)
        self.assertEqual(result['status'],'passed')
        reversed_result=audit.targeted_intervals(g,list(reversed(r)))
        self.assertEqual(result['status'],reversed_result['status'])
        for a,b in zip(result['endpoints'],reversed_result['endpoints']):
            self.assertAlmostEqual(a['difference_nm_ps'],b['difference_nm_ps'],places=15)
            np.testing.assert_allclose(a['interval_nm_ps'],b['interval_nm_ps'],rtol=0,atol=1e-15)
        for b in r:b['velocities_nm_ps'][2,0,0]+=.019
        result=audit.targeted_intervals(g,r)
        self.assertEqual(result['status'],'inconclusive')
        self.assertFalse(result['endpoints'][0]['passed'])
        self.assertGreaterEqual(result['endpoints'][0]['welch_df'],511)
        with self.assertRaises(ValueError):audit.targeted_intervals(g[:-1],r)
        r[0]['velocities_nm_ps'][2,0,0]=float('nan')
        with self.assertRaises(ValueError):audit.targeted_intervals(g,r)
        flat=[sample() for _ in range(512)]
        with self.assertRaises(ValueError):audit.targeted_intervals(flat,flat)

    def test_original_point_limits_and_image_ambiguity(self):
        a=[sample() for _ in range(4)];b=copy.deepcopy(a)
        self.assertEqual(audit.point_comparison(a,b,np.zeros((4,3)))['status'],'passed')
        for s in b:s['velocities_nm_ps'][2,0,0]=.021
        self.assertEqual(audit.point_comparison(a,b,np.zeros((4,3)))['status'],'failed')
        b=copy.deepcopy(a);b[0]['positions_nm'][1,0,0]=.8
        with self.assertRaisesRegex(ValueError,'ambiguous'):audit.point_comparison(a,b,np.zeros((4,3)))

    def test_fixed_multiplier_is_conservative_at_minimum_welch_df(self):
        # Simpson integration checks the one-sided t tail without a SciPy dependency.
        df=511;critical=2.15;n=6000;h=critical/n
        constant=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(df*math.pi)
        def pdf(x):return constant*(1+x*x/df)**(-(df+1)/2)
        integral=(pdf(0)+pdf(critical)+sum((4 if i%2 else 2)*pdf(i*h) for i in range(1,n)))*h/3
        self.assertLess(.5-integral,.05/3)


if __name__=='__main__':unittest.main()
