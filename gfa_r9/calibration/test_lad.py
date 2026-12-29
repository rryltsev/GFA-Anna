"""Synthetic optima and counterexamples for the LAD subgradient check."""
from pathlib import Path
import sys,unittest
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parent))
from lad import certificate,limits,weights

class TestLAD(unittest.TestCase):
    def test_weights(self):
        rows=[dict(system=s,series_id=g) for s,g in [('a','a1'),('a','a1'),('a','a2'),('b','b1')]]
        w=weights(rows)
        self.assertEqual(w,[Fraction(1,4),Fraction(1,4),Fraction(1,2),Fraction(1)])
        self.assertEqual(limits([1,2,3,7],w),(3,7))
    def test_positive(self):
        x=[0,1,2,3];y=[1,3,5,7];w=[Fraction(1)]*4
        self.assertEqual(certificate(x,y,w,1,2)['train_loss'],0)
        for a,b in [(4,0),(2.5,1),(2,2),(1,-1)]:
            with self.assertRaises(ArithmeticError):certificate(x,y,w,a,b)
    def test_boundary(self):
        x=[0,1,2,3];y=[7,5,3,1];w=[Fraction(1)]*4
        for a in (3,4,5):
            self.assertEqual(certificate(x,y,w,a,0)['intercept_span'],2)
        with self.assertRaises(ArithmeticError):certificate(x,y,w,2.5,1)
    def test_constant_feature(self):
        x=[3]*3;y=[1,2,3];w=[Fraction(1)]*3
        self.assertEqual(certificate(x,y,w,2,0)['train_loss'],certificate(x,y,w,-4,2)['train_loss'])

if __name__=='__main__':unittest.main()
