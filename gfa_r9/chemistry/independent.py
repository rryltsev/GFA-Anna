"""Independent check of release distances using dense element vectors. Needs local source tables."""
import csv, fractions, argparse
from pathlib import Path
import numpy as np

def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def main(root,base):
    here=Path(__file__).resolve().parent
    lab=rows(root/'results/labels.csv')
    ext=rows(base/'lit01/training_blocked.csv')
    g=rows(base/'lit04/pool/pool.csv')
    db=lab+ext+g
    elems=sorted({x for r in db for x in r['system'].split('-')})
    def coord(r):
        k,*fr=r['key'].split('|')
        values=dict(zip(k.split('-'),map(fractions.Fraction,fr)))
        return [float(values.get(e,0)) for e in elems]
    zz={r['obs_id']:coord(r) for r in db}
    pts={(r['system'],r['variant'],r['pool'],r['obs_id']):r for r in rows(here/'inputs/points.csv')}
    total=0;maxerr=0
    for r in rows(here/'tables/support.csv'):
        s,v,k=r['system'],r['variant'],r['pool']
        te=[t for t in lab if t['system']==s]
        tr=[t for t in lab if t['source_group']!=te[0]['source_group']] if v=='strict' else ext if v=='blocked' else g
        if k=='pruned':tr=[t for t in tr if len(set(t['system'].split('-'))&set(s.split('-')))<2]
        if k in ('positive','conditional'):tr=[t for t in tr if float(t['low']) >= (5 if k=='positive' else 1)]
        if k=='BMG':tr=[t for t in tr if t['gfa']=='BMG']
        X=np.array([zz[t['obs_id']] for t in te])
        Y=np.array([zz[t['obs_id']] for t in tr])
        D=np.abs(X[:,None,:]-Y).sum(2)/2.
        groups=np.array([t['source_group'] for t in tr])
        M=np.sort(np.array([D[:,groups==j].min(1) for j in set(groups)]),axis=0)
        missing=X[:,Y.max(0)==0].sum(1)
        single=X[:,(np.array([Y[groups==j].max(0)>0 for j in set(groups)]).sum(0)==1)].sum(1)
        for col,c in [('nearest',M[0]),('absent_fraction',missing),('single_fraction',single)]+([('next_source',M[1])] if len(M)>1 else []):
            e=np.max(np.abs(c-[float(pts[s,v,k,t['obs_id']][col])for t in te]))
            maxerr=max(maxerr,e);total+=len(c)
    if maxerr>=1.e-12 or total!=4655:raise ValueError((total,maxerr))
    print('OK | independent L1 audit',total,maxerr)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parent.parent)
    ap.add_argument('--base',type=Path,required=True)
    main(**vars(ap.parse_args()))
