import math
import random
import unittest
from validate_phase02_csvr_multiseed import check_processed_mdp, evaluate

class CsvrComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases=[]
        for seed in range(10):
            rng=random.Random(seed)
            cls.cases.append([rng.gammavariate(5.,1.) for _ in range(10000)])

    def test_independent_synthetic_gamma_and_detects_shift(self):
        first,second=self.cases[:5],self.cases[5:]
        self.assertEqual(evaluate(first,second)['status'],'passed')
        shifted=[[v+2.0 for v in replica] for replica in second]
        self.assertEqual(evaluate(first,shifted)['status'],'failed')

    def test_invalid_sample_and_replica_count_are_rejected(self):
        altered=[replica[:] for replica in self.cases[:5]]
        altered[0][0]=math.nan
        with self.assertRaises(ValueError):
            evaluate(altered,self.cases[5:])
        with self.assertRaises(ValueError):
            evaluate(self.cases[:4],self.cases[5:])

    def test_changed_reference_thermostat_or_seed_is_rejected(self):
        text = '''integrator = md-vv
dt = 0.002
nsteps = 120000
nstcalcenergy = 10
nstenergy = 10
comm-mode = none
ld-seed = 17
pbc = xyz
tcoupl = v-rescale
nsttcouple = 1
tc-grps = System
tau-t = 0.1
ref-t = 300
pcoupl = no
gen-vel = no
constraint-algorithm = lincs
lincs-order = 8
lincs-iter = 2
'''
        check_processed_mdp(text,17)
        for changed in (text.replace('tcoupl = v-rescale','tcoupl = no'),
                        text.replace('ld-seed = 17','ld-seed = 42'),
                        text+'ref-t = 300\n'):
            with self.assertRaises(ValueError):
                check_processed_mdp(changed,17)

if __name__=='__main__':
    unittest.main()
