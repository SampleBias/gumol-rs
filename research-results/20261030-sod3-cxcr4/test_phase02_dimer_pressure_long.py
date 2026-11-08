"""Independent dimer-projection and long-comparison safeguards."""
import json
import unittest

import numpy as np
import generate_phase02_dimer_pressure_long as generator
import validate_phase02_dimer_pressure_long as audit


class DimerPressureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record=json.loads((audit.GATE/'dimer-pressure-long-reference.json').read_text())

    def test_all_prespecified_cases_and_independent_checks_pass(self):
        self.assertEqual(self.record['status'],'passed')
        self.assertEqual({(c['fixture'],c['dt_fs']) for c in self.record['cases']},{(name,dt) for name in generator.CASES for dt in (1.,2.)})
        for case in self.record['cases']:
            self.assertIsNone(case['error']);c=case['comparison']
            self.assertEqual(c['status'],'passed')
            self.assertLessEqual(c['max_error']['independent_pressure_bar'],.005)
            self.assertLessEqual(c['max_error']['independent_impulse_kj_mol'],.002)
            self.assertGreater(c['constraint_signal_max_bar'],1e-4)
            self.assertGreater(c['gumol_max_step_scale_change'],1e-6)
            for crossing in c['crossings'].values():
                self.assertIsNotNone(crossing['gumol_first_sample_step'])
                self.assertIsNotNone(crossing['gromacs_first_sample_step'])

    def test_generator_bond_geometry_and_angular_velocities(self):
        for name,case in generator.CASES.items():
            self.assertEqual(audit.FIXTURES[name].read_text(),generator.generate(name))
            p=np.asarray(case['positions']);v=np.asarray(case['velocities']);box=np.asarray(case['box'])
            for a,b in ((0,1),(2,3)):
                r=audit.image(p[a]-p[b],box)
                self.assertAlmostEqual(float(np.linalg.norm(r)),.1,places=9)
                self.assertAlmostEqual(float(r@(v[a]-v[b])),0.,places=9)

    def test_independent_projection_satisfies_constraints_and_translation_invariance(self):
        for case in generator.CASES.values():
            x=np.asarray(case['positions']);v=np.asarray(case['velocities']);box=np.asarray(case['box']);dt=.002
            result=audit.reconstruct(x,v,box,dt)
            trial=x+dt*(v+.5*dt*result['force']/audit.MASS[:,None])
            for (a,b),lam in zip(((0,1),(2,3)),result['lambdas']):
                old=audit.image(x[a]-x[b],box);r=audit.image(trial[a]-trial[b],box)
                projected=r+lam*(1/audit.MASS[a]+1/audit.MASS[b])*old
                self.assertAlmostEqual(float(np.linalg.norm(projected)),.1,places=10)
            shifted=np.mod(x+np.array([2.2,-7.,.5]),box)
            shifted_result=audit.reconstruct(shifted,v,box,dt)
            np.testing.assert_allclose(result['force'],shifted_result['force'],atol=1e-10)
            np.testing.assert_allclose(result['constraint_virial'],shifted_result['constraint_virial'],atol=1e-7)
            np.testing.assert_allclose(result['pressure'],shifted_result['pressure'],atol=1e-7)

    def test_reconstruction_rejects_invalid_and_ambiguous_inputs(self):
        c=generator.CASES['slanted'];x=np.array(c['positions']);v=np.array(c['velocities']);box=np.array(c['box'])
        with self.assertRaises(ValueError):audit.reconstruct(x,v,box,0.)
        bad=x.copy();bad[0,0]=float('nan')
        with self.assertRaises(ValueError):audit.reconstruct(bad,v,box,.001)
        bad=x.copy();bad[2]=bad[0]+np.array([.8,0.,0.])
        with self.assertRaises(ValueError):audit.reconstruct(bad,v,box,.001)
        with self.assertRaises(ValueError):audit.image(np.array([2.,0.,0.]),np.array([4.,4.,4.]))

    def test_comparison_detects_pressure_and_impulse_tampering(self):
        # Synthetic self-consistent samples exercise comparison guards, not physics validation.
        case=generator.CASES['slanted'];x0=np.asarray(case['positions']);box0=np.asarray(case['box'])
        v=np.asarray([[.20,.014,.010],[.20,.014,.010],[-.005,.21,-.015],[-.005,.21,-.015]])
        frames=[];reference={k:[] for k in ('position','velocity','force','box','pressure')}
        for step in range(1001):
            box=box0*(1+1e-5*step);x=x0+v*(step*.001)
            pred=audit.reconstruct(x,v,box,.001);scale=(1+1e-5*(step+1))/(1+1e-5*step)
            frame={'step':step,'time_ps':step*.001,'positions_nm':x.tolist(),'velocities_nm_ps':v.tolist(),
                   'forces_kj_mol_nm':pred['force'].tolist(),'box_nm':box.tolist(),
                   'pressure_bar':pred['pressure'].tolist(),'position_virial_kj_mol':pred['constraint_virial'].tolist(),
                   'applied_scale':(np.eye(3)*scale).tolist()}
            frames.append(frame)
            if step%10==0:
                for k,value in [('position',x.ravel()),('velocity',v.ravel()),('force',pred['force'].ravel()),
                                ('box',np.r_[box,[0,0,0]]),('pressure',pred['pressure'].ravel())]:
                    reference[k].append(np.r_[step*.001,value].tolist())
        data={'schema_version':1,'dt_fs':1.,'frames':frames}
        self.assertEqual(audit.compare(data,reference,1.,'slanted')['status'],'passed')
        reference['pressure'][5][1]+=.1
        damaged=audit.compare(data,reference,1.,'slanted')
        self.assertEqual(damaged['status'],'failed')
        self.assertGreater(damaged['failed_checks']['independent_pressure_bar'],0)
        reference['pressure'][5][1]-=.1
        frames[50]['position_virial_kj_mol'][0][0]+=.1
        damaged=audit.compare(data,reference,1.,'slanted')
        self.assertGreater(damaged['failed_checks']['independent_impulse_kj_mol'],0)

    def test_formula_detects_omitting_constraint_contribution(self):
        for case in self.record['cases']:
            c=case['comparison'];sample=c['strongest_signal_sample']
            predicted=np.asarray(sample['independent_pressure_bar']);contribution=np.asarray(sample['constraint_pressure_bar']);reference=np.asarray(sample['reference_pressure_bar'])
            self.assertLess(np.max(np.abs(predicted-reference)),.005)
            self.assertGreater(np.max(np.abs(predicted-contribution-reference)),.005)


if __name__=='__main__':unittest.main()
