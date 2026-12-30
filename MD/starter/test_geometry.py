import unittest
import numpy as np
from spin_geometry import ring_twist, odd_coordinate, cage_overlap, transition_counts

def ring(n,z,phase):
    phi=2*np.pi*np.arange(n)/n+phase
    return np.c_[np.cos(phi),np.sin(phi),np.full(n,z)]

class GeometryTests(unittest.TestCase):
    def test_twist_symmetries(self):
        rng=np.random.default_rng(847)
        for n,ref,base in [(3,"eclipsed",0),(5,"staggered",np.pi/5)]:
            R=ring(n,-1,.3);S=ring(n,1,.3+base+.18)
            func=lambda P,Q:ring_twist(P,Q,ref,min_order=.7)["theta"]
            for _ in range(30):
                O=np.linalg.qr(rng.normal(size=(3,3)))[0]
                if np.linalg.det(O)<0: O[0]*=-1
                t=rng.normal(size=3)
                A=R[rng.permutation(n)]@O+t; B=S[rng.permutation(n)]@O+t
                self.assertAlmostEqual(func(A,B),.18)
                self.assertAlmostEqual(func(B,A),.18)
                self.assertAlmostEqual(func(-A,-B),-.18)
                self.assertAlmostEqual(ring_twist(A,B,ref,axis=-O[2])['theta'],.18)
    def test_achiral(self):
        for n,ref,base in [(3,"eclipsed",0),(5,"staggered",np.pi/5)]:
            for sign in (-1,1):
                v=ring_twist(ring(n,-1,0),ring(n,1,sign*base),ref)
                self.assertAlmostEqual(v["theta"],0.)
    def test_bad_axis(self):
        a=ring(3,0,0)
        with self.assertRaises(ValueError):ring_twist(a,a)
    def test_triplet(self):
        d=np.eye(3);w=np.eye(3)
        self.assertAlmostEqual(odd_coordinate(d,w)['value'],1.)
        self.assertAlmostEqual(odd_coordinate(-d,w)['value'],-1.)
        self.assertAlmostEqual(odd_coordinate(-d,w[:,[0,2,1]])['value'],1.)
        self.assertAlmostEqual(odd_coordinate(d,np.ones((3,3)))['value'],0.)
        with self.assertRaises(ValueError):odd_coordinate(d,w*0)
    def test_segments(self):
        s=[-1,0,1,1,-1,-1,1]; seg=[0,0,0,0,1,1,0]
        np.testing.assert_array_equal(transition_counts(s,seg,1),np.eye(2,dtype=int))
        np.testing.assert_array_equal(transition_counts(s,seg,2),[[0,1],[0,0]])
        self.assertEqual(transition_counts(s,seg,6).sum(),0)
        self.assertAlmostEqual(cage_overlap([11,20,30],[11,40,30]),.5)

if __name__=='__main__':unittest.main()
