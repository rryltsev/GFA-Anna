"""A small synthetic end-to-end test with a known coherent periodic translation."""
from pathlib import Path
import sys,os,json,tempfile,unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
try:
    import ase
    import review
except ImportError as exc:
    raise unittest.SkipTest(str(exc))
class TestReport(unittest.TestCase):
    def test_trajectory_and_report(self):
        home=Path.cwd()
        with tempfile.TemporaryDirectory() as tmp:
            try:
                os.chdir(tmp)
                root=Path('runs/screen/Ni_P1')
                np.random.seed(321)
                for mode in ('hold1600','observe1600'):
                    sub=root/mode; sub.mkdir(parents=True)
                    r=np.ones((101,8))
                    r[:,0]=np.arange(101)*10
                    np.savetxt(sub/'thermo.csv',r,delimiter=',',comments='',header='t_fs,T_K,p_GPa,V_A3,U_eV,K_eV,fmax_eV_A,rmin_A')
                (sub/'stats.json').write_text(json.dumps(dict(duration_ps=1.,dt_fs=1.)))
                pos=(np.indices((10,10,10)).reshape(3,-1).T+np.random.uniform(-.22,.22,(1000,3)))*2.7
                t=np.arange(1001);x=pos+.0002*t[:,None,None]
                np.savez(sub/'chunk_0001000.npz',xyz=x.astype('f4'),cell=np.repeat((np.eye(3)*27)[None],len(t),0),
                      v=np.full_like(x,.0002,dtype='f4'),forces=np.zeros_like(x,dtype='f4'),step=t,t_fs=t,
                      numbers=np.repeat([40,28,13],[550,300,150]),ids=np.arange(1,1001))
                review.evaluate('Ni_P1',1600)
                review.report()
                check=json.loads(Path('results/Ni_P1_1600/qc.json').read_text())
                self.assertEqual(check['status'],'insufficient')
                self.assertIn('Ni_P1',Path('reports/pilot.md').read_text())
                self.assertLess(check['species']['Zr']['msd_last_A2'],1.e-8)
            finally:
                os.chdir(home)
if __name__=='__main__':unittest.main()
