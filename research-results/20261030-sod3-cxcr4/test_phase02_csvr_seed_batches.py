"""Numerical, seed and error guards for the analytical CSVR comparison."""
import json
import math
import unittest

import numpy as np
import generate_phase02_csvr_seed_batches as generator
import validate_phase02_csvr_seed_batches as audit
import audit_phase02_csvr_cross_fixture as cross_fixture


class CsvrSeedBatchTests(unittest.TestCase):
    def test_generated_seed_labels_and_fixture_are_unique_and_reproducible(self):
        batches=generator.seed_batches()
        self.assertEqual(batches,json.loads(audit.LABELS.read_text()))
        self.assertEqual(generator.fixture(),audit.FIXTURE.read_text())
        seeds=[s for groups in batches.values() for batch in groups.values() for s in batch]
        self.assertEqual(len(seeds),len(set(seeds)))
        self.assertEqual(len(seeds),2*(4*1024+512+2048))

    def test_poisson_mixture_matches_central_closed_form(self):
        for x in (.2,1.,5.,15.):
            expected=1-math.exp(-x/2)*sum((x/2)**j/math.factorial(j) for j in range(5))
            self.assertAlmostEqual(audit.noncentral_cdf(x,10,0.,1.),expected,places=12)
        with self.assertRaises(ValueError):audit.noncentral_cdf(1.,9,1.,1.)
        with self.assertRaises(ValueError):audit.theory(float('nan'),1)

    def test_noncentral_analytical_statistics_against_numpy_samples(self):
        rng=np.random.default_rng(93857)
        for steps in (1,100):
            t=audit.theory(.17,steps)
            values=t['scale']*rng.noncentral_chisquare(10,t['noncentrality'],200000)
            result=audit.assess(values,.17,steps)
            self.assertEqual(result['status'],'passed')
            self.assertEqual(len(result['checks']),5)
            self.assertLess(t['cdf'][0],t['cdf'][1]);self.assertLess(t['cdf'][1],t['cdf'][2])
            shifted=audit.assess(values+1.,.17,steps)
            self.assertEqual(shifted['status'],'failed')
        with self.assertRaises(ValueError):audit.assess(np.ones(512),.17,1)
        values=np.ones(512);values[0]=float('nan')
        with self.assertRaises(ValueError):audit.assess(values,.17,1)

    def test_cross_fixture_correlation_rejects_invalid_series(self):
        self.assertAlmostEqual(cross_fixture.corr([1.,2.,3.],[2.,4.,6.]),1.)
        with self.assertRaises(ValueError):cross_fixture.corr([1.,1.],[2.,3.])
        with self.assertRaises(ValueError):cross_fixture.corr([1.,2.],[1.])
        with self.assertRaises(ValueError):cross_fixture.corr([1.,float('nan')],[1.,2.])


if __name__=='__main__':unittest.main()
