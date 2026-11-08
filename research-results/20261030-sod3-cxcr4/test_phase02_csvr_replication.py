"""Statistical and seed controls for the targeted replication."""
import unittest
import numpy as np
import validate_phase02_csvr_replication as audit


class CsvrReplicationTests(unittest.TestCase):
    def test_interval_width_and_decision(self):
        rng=np.random.default_rng(712);g=[];r=[]
        for _ in range(audit.COUNT):
            g.append({'velocities_nm_ps':rng.normal(0,.03,(3,4,3))})
            r.append({'velocities_nm_ps':rng.normal(0,.03,(3,4,3))})
        result=audit.targeted_intervals(g,r)
        self.assertEqual(result['status'],'passed')
        for endpoint in result['endpoints']:
            self.assertGreaterEqual(endpoint['welch_df'],audit.COUNT-1)
            self.assertAlmostEqual(endpoint['interval_nm_ps'][1]-endpoint['difference_nm_ps'],2.15*endpoint['standard_error_nm_ps'])
        for s in r:s['velocities_nm_ps'][2,0,0]+=.019
        self.assertEqual(audit.targeted_intervals(g,r)['status'],'inconclusive')
        with self.assertRaises(ValueError):audit.targeted_intervals(g[:-1],r)
        r[0]['velocities_nm_ps'][2,0,0]=float('nan')
        with self.assertRaises(ValueError):audit.targeted_intervals(g,r)

    def test_replication_seed_ranges_do_not_overlap_previous(self):
        gumol=set(range(audit.CONFIG['gumol_start'],audit.CONFIG['gumol_start']+audit.COUNT))
        gromacs=set(range(audit.CONFIG['gmx_start'],audit.CONFIG['gmx_start']+audit.COUNT))
        self.assertFalse(gumol & gromacs)
        for config in audit.prior.DATASETS.values():
            for start in ('gumol_start','gmx_start'):
                labels=set(range(config[start],config[start]+config['count']))
                self.assertFalse(labels & gumol);self.assertFalse(labels & gromacs)


if __name__=='__main__':unittest.main()
