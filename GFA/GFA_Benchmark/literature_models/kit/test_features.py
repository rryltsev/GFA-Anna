import unittest,math
from descriptors import make
class TestFeatures(unittest.TestCase):
    def test_features(self):
        # Synthetic, unit tests only.
        props={e:dict(Rm=v,Eea=v,Hf=v,W=v,Tb=100*v,K=v) for e,v in [('A',1),('B',3)]}
        h={('A','B'):-20}
        self.assertEqual(make('AB',[.5,.5],props,'X20_RF',h),
                         make('BA',[.5,.5],props,'X20_RF',h))
        a=make('AB',[.5,.5],props,'X20_RF',h)
        self.assertAlmostEqual(a['Tb2'],150.)
        self.assertAlmostEqual(a['Hmix'],-20.)
        self.assertEqual(a['Wd'],.5)
        self.assertAlmostEqual(a['s'],math.log(2))
        b=make('AB',[.5,.5],props,'X21_C')
        self.assertEqual([b[k] for k in ['Rm1','dEea','Hf1']],[2.,.5,2.])
        with self.assertRaises(KeyError):make('AB',[.5,.5],props,'X20_RF',{})
