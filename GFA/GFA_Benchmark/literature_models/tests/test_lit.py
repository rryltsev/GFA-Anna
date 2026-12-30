import unittest
from predict import *
from metrics import metric
from area import boundary,mass
class TestProtocol(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=js(L/'config.json')
        _,cls.d,cls.b=load(cls.c)
    def test_cross(self):
        d=self.d
        self.assertEqual(d.system.nunique(),9)
        self.assertEqual([sum(d.low>=z) for z in [2,5,10]],[55,9,3])
        self.assertEqual(sum(d.sum_raw>100),3)
        self.assertEqual(len(self.b),41)
        for s,u,t in folds(d,self.b,self.c):
            self.assertFalse(set(u.source_group)&set(t.source_group))
            if s=='Ag-Mg-Yb':self.assertEqual(len(u),91)
    def test_leakage(self):
        s,u,t=next(folds(self.d,self.b,self.c))
        q=u.iloc[:3].copy()
        q.iloc[0,q.columns.get_loc('system')]=s+'-Zr'
        q.iloc[1,q.columns.get_loc('source_group')]=t.source_group.iloc[0]
        q.iloc[2,q.columns.get_loc('key')]=t.key.iloc[0]
        self.assertEqual(block(q,t),['system_or_superset','source','duplicate'])
        alt=self.d.copy();alt.loc[t.index,'low']=1234.
        v=next(folds(alt,self.b,self.c))[1]
        pd.testing.assert_frame_equal(u,v)
        e=tuple(s.split('-'));X=t[XYZ].values
        for fit in [xlit.fit,extra.fit]:
            a=fit(raw(u),u.low.values,20261228,heats)(e,X)
            b=fit(raw(v),v.low.values,20261228,heats)(e[::-1],X[::-1,::-1])
            for k in a:np.testing.assert_allclose(a[k],b[k][::-1],atol=1e-10,rtol=1e-10,equal_nan=True)
    def test_geom(self):
        e=('B','Co','W');X=self.d[self.d.system=='B-Co-W'][XYZ].values
        a=predict_system(e,radii,heats)
        for ix in itertools.permutations(range(3)):
            p=tuple(e[i] for i in ix)
            t=predict_system(p,radii,heats)
            np.testing.assert_allclose(score_compositions(X,a)['H'],score_compositions(X[:,ix],t)['H'],rtol=0,atol=1e-10)
        self.assertFalse(predict_system(e,dict.fromkeys(e,5),heats)['centres']['H'])
        self.assertFalse(predict_system(e,radii,dict.fromkeys(itertools.combinations(e,2),0))['centres']['H'])
        self.assertFalse(predict_system(e,radii,{})['centres']['H'])
    def test_budget(self):
        for n in [10,100,200,400]:
            X=grid(n)
            self.assertEqual(len(X),n*n);np.testing.assert_allclose(X.mean(0),1/3)
            for x in [np.ones(len(X)),X[:,1],np.round(X[:,2],1)]:
                for q in self.c['budgets']:
                    self.assertAlmostEqual(mass(x,*boundary(np.sort(x),q,1e-9),1e-9).mean(),q)
    def test_ties(self):
        y=np.array([1,1,2,3,3])
        r=metric(y,np.zeros(5),1e-9)
        self.assertEqual(r['C'],.5);self.assertAlmostEqual(r['hit2'],.7)
        self.assertEqual(r['pairs'],8)
        self.assertAlmostEqual(lad(-y,y,np.ones(5))[1],0)
    def test_feature_invariance(self):
        s='Cu-Mg-Yb';e=tuple(s.split('-'));x=self.d[self.d.system==s][XYZ].values
        a=physical.scores(e,x,radii,heats);b=physical.scores(e[::-1],x[::-1,::-1],radii,heats)
        for k in a:np.testing.assert_allclose(a[k],b[k][::-1],atol=1e-10,equal_nan=True)
        self.assertTrue(np.allclose(physical.scores(('Pd','Ni','P'),np.array([[.4,.4,.2]]),radii,heats)['G20'],-np.log10(7.116249392)))
if __name__=='__main__':unittest.main()
