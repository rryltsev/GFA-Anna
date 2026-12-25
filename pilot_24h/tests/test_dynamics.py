"""CPU integration tests using a synthetic periodic solid. No ML model or GPU."""
import os,sys,tempfile,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
try:
    from ase.calculators.lj import LennardJones
    import dynamics as md
    import screen
    import review
except ImportError as e:
    raise unittest.SkipTest(str(e))
class TestMD(unittest.TestCase):
    def setUp(self):
        self.home=Path.cwd()
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir,self.home)
        os.chdir(tmp.name)
        for d in ('runs','results','reports'):Path(d).mkdir()
        md.guard=lambda:None
        md.progress=lambda *args,**kwargs:None
        md.end=1e20
        self.a=md.Atoms('Cu',cell=2.6*np.eye(3),pbc=True).repeat((4,4,4))
        self.a.calc=LennardJones(epsilon=.03,sigma=2.3,rc=4.)
        self.a.calc._eager=None
        md.thermalize_momenta(self.a,temperature_K=2300,rng=np.random.default_rng(54321))
        md.thermal_start(self.a)
    def test_restart(self):
        for mode in ('NVE','NVT','NPT'):
            a=self.a.copy();a.calc=self.a.calc
            d=md.make(a,mode,1,2300)
            for i in range(10):
                if mode=='NPT':md.ramp(d,2300-i*2)
                d.step()
            md.checkpoint('ck.npz',a,d,10)
            chk=md.restart_check('ck.npz',a,d,mode,2282)
            self.assertTrue(chk['passed'])
            self.assertLess(chk['xyz_A'],1e-11)
    def test_chunk(self):
        a=self.a;d=md.make(a,'NVT',.5,2300)
        s=md.segment(a,d,'test',Path('runs'),'mini','NVT',.5,200,2300,measure=True)
        r=review.thermo(Path('runs/mini'),len(a))
        self.assertGreater(r['T_K']['mean'],0)
        with np.load('runs/mini/chunk_0000400.npz') as x:
            self.assertEqual(x['v'].shape,(201,64,3))
            self.assertAlmostEqual(float(x['t_fs'][-1]),200.)
    def test_time(self):
        ms={k:dict(sps_io=6.31,tests=[dict(seconds=10)]) for k in ['NPT','NVT']}
        rates={s:dict(**ms,seconds=200) for s in screen.systems}
        for dt in [1,.5]:
            p=screen.choose(rates,dt,70000.)
            self.assertLess(p['steps_total']/6.31,70000.)
            self.assertAlmostEqual(p['total_ps_per_system']*4000,p['steps_total']*dt)
        with self.assertRaises(TimeoutError):screen.choose(rates,1.,100.)
if __name__=='__main__':unittest.main()
