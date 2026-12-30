import json,itertools,unittest,math,random
from collections import Counter
from statistics import fmean
from score import ROOT,read,index,score,metric
from xiong import xiong,entropy,generate

class TestR9(unittest.TestCase):
    def setUp(self):
        self.obs=read(ROOT/'data/r9_report.csv')
        self.x=read(ROOT/'data/r9_inputs.csv')
        self.control=read(ROOT/'checks/report_C.csv')
        self.const=[dict(obs_id=r['obs_id'],score=1) for r in self.x]

    def test_integrity(self):
        self.assertEqual(index(self.x).keys(),index(self.obs).keys())
        self.assertEqual(len(self.x),120)
        self.assertEqual(sum(float(r['sum_at'])>100 for r in self.obs),3)
        self.assertEqual(Counter(int(r['design_packing']) for r in self.obs),{0:63,1:57})
        for threshold,num,both in [(2,55,6),(5,9,2),(10,3,1)]:
            y=Counter(r['system'] for r in self.obs if float(r['dmax_mm'])>=threshold)
            no={r['system'] for r in self.obs if float(r['dmax_mm'])<threshold}
            self.assertEqual((sum(y.values()),len(set(y)&no)),(num,both))

    def test_random(self):
        stats,series=score(self.obs,self.const)
        self.assertEqual([stats[x] for x in ('systems','series','sources','n','pairs')],[9,9,7,120,641])
        self.assertEqual(stats['C'],.5)
        self.assertAlmostEqual(stats['hit2'],.39986193907762535)
        self.assertAlmostEqual(stats['regret2_mm'],1.001138038311241)
        for x in series:
            row=next(r for r in self.control if r['system']==x['system'])
            for col in ('n','pairs','leaders'): self.assertEqual(x[col],int(row[col]))
            n,b=x['n'],x['leaders']
            self.assertAlmostEqual(x['hit2'],1-math.comb(n-b,2)/math.comb(n,2))

    def test_report_reconstruction(self):
        for m,reported in [('W',51.16),('minusP',57.60),('H',53.35),('RF',53.30)]:
            values=[]
            for x in self.control:
                den=2*int(x['pairs'])
                cand=[v for v in range(den+1) if abs(v/den*100-float(x['C_pct_'+m]))<=.050000001]
                self.assertEqual(cand,[int(x['score2_'+m])])
                values.append(cand[0]/den)
            self.assertLess(abs(fmean(values)*100-reported),.005001)

    def test_ties_and_units(self):
        a=metric([1,3,1,2],[2,1,1,1],[1,3,1,2])
        self.assertAlmostEqual(a['hit2'],1/3)
        self.assertEqual(a['MAE_mm'],0)
        self.assertEqual(metric([1,2,3],[3,2,1])['C'],0)
        self.assertEqual(metric([1,2,2],[1,2,2])['hit2'],1.0)
        self.assertEqual(metric([1,2,2],[1,2,2])['pairs'],2)
        self.assertEqual(metric([1,2,3],[1,1.0000001,2],tol=1.e-6)['ties'],1)

    def test_gamma1(self):
        p=list(generate(self.x))
        s=[dict(obs_id=r['obs_id'],score=entropy([float(r['fraction_'+str(j)]) for j in (1,2,3)])) for r in self.x]
        random.Random(813).shuffle(p)
        a=score(self.obs,p)
        self.assertEqual(a,score(self.obs,s))
        self.assertAlmostEqual(a[0]['C'],.587060381038161)
        self.assertAlmostEqual(a[0]['hit2'],2/9)
        self.assertAlmostEqual(a[0]['regret2_mm'],1.7222222222222223)
        self.assertEqual(a,score(self.obs,read(ROOT/'examples/gamma1.csv')))

    def test_gamma23(self):
        x=[1/3]*3
        result=xiong(x,100,-28)
        s=math.log(3)
        self.assertAlmostEqual(result['gamma3'],s**3+(100*s-78)/(7+math.exp(1917-1744*s)))
        self.assertAlmostEqual(result['D3_mm'],1.006*result['gamma3']-.1746)
        for v in [[.99,.008,.002],[.25]*4,[.04,.30,.66]]:
            r=xiong(v,17,-11)
            self.assertTrue(math.isfinite(r['gamma3']))
            for perm in itertools.permutations(v): self.assertEqual(r,xiong(perm,17,-11))
        with self.assertRaises(ValueError):list(generate(self.x,'gamma3'))

    def test_validation(self):
        for p in [self.const[:-1],self.const+[self.const[0]], [dict(self.const[0],score='nan')]+self.const[1:],
                  [dict(self.const[0],pred_mm=1)]+self.const[1:]]:
            with self.assertRaises(ValueError):score(self.obs,p)

    def test_overlap(self):
        ov=read(ROOT/'checks/U00_overlap.csv')
        self.assertEqual(sum(int(a['distinct_R9_match']) for a in ov),28)
        self.assertEqual(sum(int(a['n_Dtrain_exact']) for a in ov),1)
        self.assertEqual(sum(int(a['n_Dtrain_superset'])>0 for a in ov),3)
if __name__=='__main__':unittest.main()
