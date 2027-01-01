import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from frames import *
def original(rows,n):
    values=[];T=[]
    for t,e,k,p,v in rows:
        epot=e/n;ekin=k/n
        etot=epot+ekin
        vola=v/n
        stress_avg=-p/10000
        values.append((etot+vola*stress_avg*6.242e-3)*96.485)
        T.append(t)
    return np.mean(values),np.mean(T)
def synthetic():
    a=np.array([[1000.,-5.,.1,10.,20.],[1100.,-6.,.2,100.,21.],[1200.,-7.,.3,200.,22.],[1300.,-8.,.4,400.,23.]])
    b=a.copy();b[-1]+=[100,1,.2,200,2]
    out=[]
    for case,x,n in [('base',a,2),('last',b,2),('swap',a[[0,2,1,3]],2),('add_initial',np.vstack(([900,-4,0,0,19],a)),2),('duplicate',a[[0,1,2,3,3]],2),('double_N',a*[1,2,2,1,2],4)]:
        h,t=original(x,n)
        tt,e,k,p,v=x.T
        assert abs(h-legacy(e,k,p,v,n).mean())<1e-12
        out.append(dict(case=case,O=h,T=t,dH=h-out[0]['O'] if out else 0,dT=t-out[0]['T'] if out else 0,H0=(EV*(e+k)+BAR*v).mean()/n,Hi=(EV*(e+k)+BAR*p*v).mean()/n,product=(EV*(e+k).mean()+BAR*p.mean()*v.mean())/n))
    return out
class Tests(unittest.TestCase):
    def test_synthetic(self):
        r=synthetic();save('tests/synthetic',r)
        self.assertAlmostEqual(r[1]['dT'],25)
        for j in [2,5]:self.assertAlmostEqual(r[j]['dH'],0)
        for j in [1,3,4]:self.assertNotEqual(r[j]['dH'],0)
        self.assertNotEqual(r[0]['Hi'],r[0]['product'])
    def test_endpoints(self):
        for x in [0,.31,1]:
            m=lambda a,b:x*a+(1-x)*b
            for shift in [0,5]:
                a=np.array([1200,-4.+shift,.2,30,14]);b=np.array([1200,-7.,.2,30,20])
                self.assertAlmostEqual(original([m(a,b)],1)[0]-m(original([a],1)[0],original([b],1)[0]),0)
    def test_seven(self):
        data=[z for z in read(OUT/'replay_old.csv') if z['series']=='A' and z['priority']=='0']
        self.assertEqual(len(data),7)
        for r in data:
            if not r['dH']:continue
            f=M/f"stucture/md_triple/pure/{r['part']}_1568K.traj"
            from ase.io import Trajectory
            with Trajectory(f) as traj:
                values=[];T=[]
                for a in traj:
                    self.assertTrue(a.has('momenta'))
                    self.assertEqual(a.get_number_of_degrees_of_freedom(),3*len(a))
                    self.assertEqual(type(a.calc).__name__,'SinglePointCalculator')
                    n=len(a);etot=a.get_potential_energy()/n+a.get_kinetic_energy()/n
                    stress=a.get_stress(include_ideal_gas=True)/GPa
                    values.append((etot+a.get_volume()/n*stress[:3].mean()*6.242e-3)*96.485)
                    T.append(a.get_temperature())
            self.assertEqual(len(T),301)
            self.assertLess(abs(np.mean(T)-float(r['T_record'])),1e-5)
            self.assertLess(abs(np.mean(values)-float(r['H_record'])),1e-6)
    def test_accounting(self):
        d=read(OUT/'coverage.csv')
        self.assertEqual(len(set((r['series'],r['id']) for r in d)),940)
        self.assertEqual(sum(z['series']=='A' for z in d),862)
        self.assertEqual(sum(z['series']=='A' and z['frames_read']=='301' for z in d),214)
        self.assertEqual(sum(z['series']=='B' and z['frames_read']=='301' for z in d),54)
        for r in read(OUT/'energy_terms.csv'):
            self.assertLess(abs(float(r['closure'])),1e-8)
            if r['residual_chapter']:self.assertLessEqual(abs(float(r['residual_chapter'])),.00500001)
        for r in read(OUT/'cross_replay.csv'):
            if r['role']=='mix':
                self.assertAlmostEqual(float(r['RC_minus_OA']),float(r['UA_minus_OA'])+float(r['RC_minus_UA']))
    def test_pressure(self):
        r=read(OUT/'frame_mixtures.csv')
        self.assertEqual(len(r),197)
        for z in r:
            self.assertLess(abs(float(z['closure'])),1e-6)
            self.assertAlmostEqual(float(z['delta_H'])-float(z['delta_O']),float(z['mix_external_all']))
            self.assertAlmostEqual(float(z['mix_sign_only']),2*float(z['mix_instant_pV'])*96.485*6.242e-7/BAR)
        for z in read(OUT/'cross_replay.csv'):
            if z['RA']:
                self.assertAlmostEqual(float(z['RA_minus_OA'])+float(z['RC_minus_RA']),float(z['RC_minus_OA']))
            else:
                self.assertIn(z['role'],('alloy','mix'))
    def test_snapshot(self):
        self.assertEqual(len(read(OUT/'symmetry.csv')),242)
        self.assertEqual(len(read(OUT/'D_coordinates.csv')),15)
        self.assertEqual(len(read(OUT/'canonical_index.csv')),493)
        self.assertEqual(len(read(OUT/'temperature_checks.csv')),23)
        self.assertEqual(len(read(OUT/'covariance.csv')),922)
        self.assertEqual(sum(bool(r['H_vs_blocks96']) for r in read(OUT/'replicas_C.csv')),96)
        self.assertEqual(sum(bool(r['new']) for r in read(OUT/'benchmark_delta.csv')),38)
        self.assertFalse(any(r['accepted_old'] for r in read(OUT/'benchmark_delta.csv')))
    def test_scores(self):
        rows=read(OUT/'scores.csv')
        for sample,v in [('CN29',1.219118245),('AN9',2.79999)]:
            self.assertAlmostEqual(float(next(r['MAE'] for r in rows if r['set']==sample and r['method']=='GRACE' and r['mask']=='full')),v,places=4)
if __name__=='__main__':unittest.main()
