"""Validate factorial multicell fixtures, comparison and failure guards."""
import copy
import json
import unittest

import numpy as np
import generate_phase02_factorial_multicell as generator
import validate_phase02_factorial_multicell as audit


class MultiCellTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record=json.loads((audit.GATE/'barostat-factorial-multicell-reference.json').read_text())

    def test_record_contains_all_cases_and_required_crossings(self):
        self.assertEqual(self.record['status'],'passed')
        self.assertEqual(len(self.record['cases']),4)
        for case in self.record['cases']:
            self.assertFalse(case['errors'])
            self.assertEqual(case['comparison']['on_late']['status'],'passed')
            self.assertEqual(case['comparison']['on_late']['crossings'],case['reference_crossings'])
            self.assertTrue(all(v is not None for v in case['reference_crossings'].values()))
            self.assertEqual(set(case['comparison']),{'on_late','on_early','off_late','off_early'})
        for dt in ('1.0','2.0'):
            self.assertLess(self.record['volume_checks'][dt]['pressure_volume_difference_bar_nm3'],1e-5)

    def test_generator_has_expected_geometry_in_both_cells(self):
        pair_displacements=[]
        for name,box in generator.BOXES.items():
            self.assertEqual(audit.FIXTURES[name].read_text(),generator.generate(name))
            rows=generator.generate(name).splitlines()[2:6]
            p=np.asarray([[float(x) for x in row[20:].split()[:3]] for row in rows]);box=np.asarray(box)
            for a,b in ((0,1),(2,3)):
                delta=p[b]-p[a];delta-=box*np.rint(delta/box)
                self.assertAlmostEqual(np.linalg.norm(delta),0.1,places=9)
            d=p[2]-p[0];d-=box*np.rint(d/box);pair_displacements.append(d)
        np.testing.assert_allclose(pair_displacements[0],pair_displacements[1],atol=1e-12)

    @staticmethod
    def fake_arm():
        frames=[];reference={key:[] for key in ('position','velocity','force','box','pressure')}
        dt=1.0;scale=1.00001
        for step in range(41):
            box=np.array([3.,3.,3.])*scale**step
            pos=np.array([[.5,.5,.5],[.6,.5,.5],[1.,1.,1.],[1.1,1.,1.]])
            vel=np.full((4,3),0.01);force=np.full((4,3),0.1);tensor=np.eye(3)*.02
            frame={'step':step,'time_ps':step*dt/1000,'positions_nm':pos.tolist(),'velocities_nm_ps':vel.tolist(),'forces_kj_mol_nm':force.tolist(),'box_nm':box.tolist(),'pressure_bar':tensor.tolist(),'position_virial_kj_mol':tensor.tolist(),'actual_position_virial_kj_mol':tensor.tolist(),'applied_scale':(np.eye(3)*scale).tolist()}
            frames.append(frame)
            rp=pos.copy();rp[0,0]+=box[0]
            for key,value in [('position',rp.ravel()),('velocity',vel.ravel()),('force',force.ravel()),('box',np.r_[box,[0,0,0]]),('pressure',tensor.ravel())]:
                reference[key].append(np.r_[step*dt/1000,value])
        return {'schema_version':1,'dt_fs':dt,'virial':'on','order':'late','frames':frames},{key:np.asarray(value) for key,value in reference.items()}

    def test_periodic_comparison_and_corruption(self):
        arm,ref=self.fake_arm()
        self.assertEqual(audit.compare(arm,ref,1.,('on','late'))['status'],'passed')
        damaged=copy.deepcopy(arm);damaged['frames'][3]['positions_nm'][0][0]+=0.001
        result=audit.compare(damaged,ref,1.,('on','late'))
        self.assertEqual(result['status'],'failed');self.assertGreater(result['failed_checks']['positions_nm'],0)
        damaged=copy.deepcopy(arm);damaged['frames'][3]['positions_nm'][0][0]=float('nan')
        with self.assertRaises(ValueError):audit.compare(damaged,ref,1.,('on','late'))
        damaged=copy.deepcopy(arm);damaged['frames'][2]['applied_scale'][0][0]+=0.01
        with self.assertRaises(ValueError):audit.compare(damaged,ref,1.,('on','late'))
        damaged=copy.deepcopy(arm);damaged['frames'][1]['time_ps']+=.001
        with self.assertRaises(ValueError):audit.compare(damaged,ref,1.,('on','late'))
        altered_ref={key:value.copy() for key,value in ref.items()}
        altered_ref['pressure'][5,1]+=0.1
        result=audit.compare(arm,altered_ref,1.,('on','late'))
        self.assertEqual(result['status'],'failed');self.assertGreater(result['failed_checks']['pressure_bar'],0)

    def test_volume_guard_detects_altered_pressure_contribution(self):
        a=next(c['paired'] for c in self.record['cases'] if c['box']=='compact' and c['dt_fs']==1.)
        b=next(c['paired'] for c in self.record['cases'] if c['box']=='extended' and c['dt_fs']==1.)
        audit.volume_check(a,b)
        b=copy.deepcopy(b);b['pressure_volume_bar_nm3'][0][0]+=0.01
        with self.assertRaises(ValueError):audit.volume_check(a,b)

    def test_absent_and_ambiguous_reference_crossing_rejected(self):
        _,ref=self.fake_arm()
        with self.assertRaises(ValueError):audit.reference_crossings(ref,1.)
        pos=np.zeros((3,4,3));boxes=np.ones((3,3))*3.;pos[1:,0,0]=1.5
        with self.assertRaises(ValueError):audit.multi.first_crossing(pos,boxes,0,0,range(3))


if __name__=='__main__':unittest.main()
