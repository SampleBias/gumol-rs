import copy
import unittest
import numpy as np
import phase2_ensemble as e


class EnsembleStatisticsTests(unittest.TestCase):
    def test_correlated_series_have_fewer_effective_samples(self):
        rng=np.random.default_rng(173)
        noise=rng.normal(size=5000)
        correlated=np.zeros_like(noise)
        for i in range(1,len(noise)):correlated[i]=.99*correlated[i-1]+noise[i]
        independent=e.describe(noise)
        dependent=e.describe(correlated)
        self.assertGreater(independent['effective_samples'],2000)
        self.assertLess(dependent['effective_samples'],100)
        for invalid in (np.ones(5000),np.full(5000,np.nan),np.ones(3)):
            with self.assertRaises(ValueError):e.describe(invalid)

    def cases(self):
        cases=[]
        for i in (-1,0,1):
            stats={}
            for engine in ('gumol','reference'):
                stats[engine]={}
                for key,base,spread in [('temperature_k',303.15,.1),('potential_kj_mol',-5500,1.),('volume_nm3',3.5,.001)]:
                    stats[engine][key]={'mean':base+i*spread,'effective_samples':100.,'half_difference':0.,'half_difference_standard_error':1.}
            cases.append({'timestep_fs':1,'status':'completed','statistics':stats})
        return cases

    def test_equivalence_requires_narrow_interval_and_sampling_and_stationarity(self):
        cases=self.cases()
        self.assertEqual(e.compare_replicas(cases)['1']['status'],'engineering_screen_passed')
        self.assertEqual(e.compare_replicas(cases[:2])['1']['status'],'incomplete')
        for field,value in [('effective_samples',5.),('half_difference',10.)]:
            changed=copy.deepcopy(cases)
            changed[0]['statistics']['gumol']['temperature_k'][field]=value
            self.assertEqual(e.compare_replicas(changed)['1']['status'],'unresolved')
        # Equal group means do not establish equivalence when intervals are wide.
        for i,case in enumerate(cases):
            for engine in ('gumol','reference'):
                case['statistics'][engine]['temperature_k']['mean']=303.15+20*(i-1)
        result=e.compare_replicas(cases)['1']['metrics']['temperature_k']
        self.assertEqual(result['difference'],0.)
        self.assertEqual(result['status'],'unresolved')


if __name__=='__main__':unittest.main()
