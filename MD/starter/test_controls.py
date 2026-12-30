import unittest
import numpy as np
from demo import controls
from offset import offset
class ControlTests(unittest.TestCase):
    def test_same_pool(self):
        self.assertEqual(controls(),{'fixed':[0,0,0],'switch':[10,8,2],'replaced':[0,0,0]})
    def test_offset(self):
        p=np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0.]])
        s=np.array(['Zr','Cu','Al','Al'])
        u=np.array([.15,.2,-.1])
        f=lambda u,p,s:offset(u,p,s,'Cu')
        k=f(u,p,s)
        self.assertTrue(k['valid'])
        self.assertAlmostEqual(k['projection'],.15)
        self.assertAlmostEqual(k['relative'],.15)
        self.assertAlmostEqual(f(-u,-p,s)['projection'],.15)
        self.assertAlmostEqual(f(-u,p,s)['projection'],-.15)
        t=np.array([3,7,9])
        v=np.array([[0,1,0],[0,0,1],[1,0,0.]])
        self.assertAlmostEqual(f(u@v+t,p[::-1]@v+t,s[::-1])['projection'],.15)
        self.assertEqual(f(u,p,['Al']*4)['reason'],'missing_group')
        self.assertEqual(f(u,p,['Zr','Zr','Cu','Cu'])['reason'],'small_axis')
    def test_input(self):
        with self.assertRaises(ValueError):offset([1]*3,np.eye(3),['Zr','Cu','Al'],'Ni')
if __name__=='__main__':unittest.main()
