import unittest
import numpy as np
import phase2_geometry as g


class GeometryTests(unittest.TestCase):
    def test_tangent_projection_removes_only_constraint_reactions(self):
        q=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
        pairs=np.array([[0,1],[0,2],[1,2]])
        reaction=np.array([[-2.,-3.,0.],[2.+4/np.sqrt(2),-4/np.sqrt(2),0.],[-4/np.sqrt(2),3.+4/np.sqrt(2),0.]])
        tangent=np.array([[0.,0.,1.],[0.,0.,2.],[0.,0.,3.]])
        projected=g.tangent_forces(q,reaction+tangent,np.ones(3)*10,pairs)
        np.testing.assert_allclose(projected,tangent,rtol=0,atol=1e-12)
        self.assertLess(np.linalg.norm(np.sum(projected,axis=0)-np.sum(reaction+tangent,axis=0)),1e-12)

    def test_periodic_unwrap_and_contact_match_exhaustive_images(self):
        q=np.array([[9.8,0.,0.],[.8,0.,0.],[.1,0.,.2]])
        box=np.ones(3)*10
        whole,owners=g.whole_molecules(q,box,[(0,1)])
        self.assertAlmostEqual(whole[1,0]-whole[0,0],1.)
        contact=g.heavy_contact_lower_bound(q,box,owners,[12,12,12],search_nm=2.)
        delta=q[0]-q[2];delta-=box*np.rint(delta/box)
        self.assertAlmostEqual(contact['distance_nm'],np.linalg.norm(delta))

    def test_singular_and_nonfinite_data_fail(self):
        q=np.array([[0.,0.,0.],[1.,0.,0.]])
        with self.assertRaises(ValueError):g.tangent_forces(q,q,np.ones(3)*10,np.array([[0,1],[1,0]]))
        with self.assertRaises(ValueError):g.tangent_forces(q,q*np.nan,np.ones(3)*10,np.array([[0,1]]))


if __name__=='__main__':unittest.main()
