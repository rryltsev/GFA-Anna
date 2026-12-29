"""M10 diagnostic: change only the order of rows at inference time, then restore IDs."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import csv,sys
import numpy as np

def run(lit,out):
    sys.path.insert(0,str(lit/'assets/xlit'))
    import m10
    with (lit.parent/'round9/Dmax.csv').open(encoding='utf-8-sig') as f:
        src=list(csv.reader(f,delimiter=';'))[1:]
    with (lit/'runs/R9/lit01/labels.csv').open(encoding='utf-8-sig') as f:
        lab=list(csv.DictReader(f))
    with (lit/'runs/R9/lit01/predictions.csv').open(encoding='utf-8-sig') as f:
        frozen={(r['model_id'],r['obs_id']):r['pred_mm'] for r in csv.DictReader(f) if r['model_id'] in ('M10_base','M10_mixup')}
    with (out/'M10/m10_predictions.csv').open(encoding='utf-8-sig') as f:
        direct={(r['variant'],r['obs_id']):r['pred_mm'] for r in csv.DictReader(f)}
    result=[]
    for s in sorted({t['system'] for t in lab}):
        g=[r for r in lab if r['system']==s];h=[r for r in src if r[1]==s]
        x=np.array([[float(t[k]) for k in ('x1','x2','x3')] for t in g])
        original=np.array([[float(Fraction(t)) for t in r[4:7]] for r in h])
        index=np.array([[t['obs_id'] for t in g].index(r[0]) for r in h])
        np.testing.assert_allclose(x[index],original,atol=1e-15,rtol=0)
        for v in ['base','mixup']:
            def predict(a):return m10.predict(s.split('-'),a,v)
            p=predict(x)
            if not np.isfinite(p).any():
                assert 'Yb' in s and all(not frozen['M10_'+v,t['obs_id']] for t in g)
                continue
            np.testing.assert_array_equal(x[index],original)
            np.testing.assert_array_equal(p,[float(frozen['M10_'+v,t['obs_id']]) for t in g])
            q=predict(x[index])[np.argsort(index)]
            np.testing.assert_array_equal(q,[float(direct[v,t['obs_id']]) for t in g])
            rng=np.random.default_rng(20261229)
            orders=[index,np.arange(len(x))[::-1]]+[rng.permutation(len(x)) for _ in range(60)]
            checks=[predict(x[ix])[np.argsort(ix)] for ix in orders]
            checks.append(np.array([predict(row[None,:])[0] for row in x]))
            def order(a):
                return [0 if abs(a[i]-a[j])<=1.e-9 else int(np.sign(a[i]-a[j])) for i,j in combinations(range(len(a)),2)]
            base=order(p)
            result.append(dict(variant=v,system=s,n=len(p),pairs=len(base),runs=len(checks),changed_raw=int(np.sum(p!=q)),
                max_raw=float(abs(p-q).max()),max_abs=float(np.max(abs(np.array(checks)-p))),
                changed_pairs=sum(sum(a!=b for a,b in zip(order(z),base)) for z in checks)))
    with (out/'order.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,result[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(result)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]))
