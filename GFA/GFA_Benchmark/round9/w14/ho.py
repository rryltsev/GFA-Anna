"""Exploratory structural test, without inferring equilibrium from other systems."""
from .audit import D,B,W,R,sha,js,rows,save,sys,json
import numpy as np
from datetime import datetime,timezone
from round9.w13.phase import direct,dual,score,fixed,get,rank
import pandas as pd
s='Al-Co-Ho'
def lock(register=False):
 p=D/'ho.json';q=p.with_suffix('.sha256')
 if register:
    assert not p.exists()
    files=[D/'ho.py',D/'phases/Ho_Al_c.json',D/'phases/Ho_Al_o.json',B/'phase_models.json',B/'predictions.csv',B/'common.py',B/'phase.py',B/'physical.py',W/'w03/yb.py']
    o=dict(utc=datetime.now(timezone.utc).isoformat(),plan='Retrospective. For each of three structural scenarios in w13 add Ho2Al17 as a single binary site, leaving other sites unchanged. Two numerical solutions and independent KKT margin. Keep all 17 Ho rods. No expansion of approved H15. Other aluminide sections do not resolve the Al-Co-Ho equilibrium at 873 K.',hashes={t.as_posix():sha(t)for t in files})
    p.write_text(json.dumps(o,indent=2),encoding='utf8')
    q.write_text(sha(p),encoding='ascii')
 assert sha(p)==q.read_text()
 for f,h in js(p)['hashes'].items():assert sha(f)==h
def evaluate(record=False):
 lock()
 g=fixed().query('system==@s')
 assert len(g)==17
 raw=get('predictions').set_index('obs_id').loc[g.obs_id]
 d=js(B/'phase_models.json')['structural'];xx=g[['x1','x2','x3']].values;y=g.low.values
 i,j=np.where(y[:,None]<y);assert len(i)==108
 def credit(a):
    z=a[j]-a[i]
    return np.where(z>1e-9,1.,np.where(z< -1.e-9,0.,.5))
 add=np.array([17/19,0.,2/19])
 sta=[];ss=[];centres=[]
 for typ in ['core','binary','extended']:
    m=d[typ][s];assert m['elements']==s.split('-')
    sites=pd.DataFrame(m['phases'],index=m['phase_names'])
    hh=np.array(m['centres']['H']);r=np.array(m['radii']);q=r/r.mean()
    assert min(abs(sites.values-add).sum(1))>1e-6
    for plus in (0,1):
        a=sites.copy()
        if plus:a.loc['Ho2Al17']=add
        zz=[]
        for n,result in enumerate(dual(a,hh,r)):
            assert result['status']=='ok'
            order=np.argsort((a.values-result['at_frac'])**2@q)
            z,p,idx,w=direct(hh[n],a.values[order],r)
            err=max(abs(z-result['at_frac']));res=max(abs(hh[n]-.85*z-.15*p))
            costs=(a.values-z)**2@q;gap=((add-z)**2)@q-costs.min()
            assert err<1.e-7 and res<1.e-10 and costs[order[idx]].max()-costs.min()<1.e-10
            centres.append([typ,plus,n+1,*z,'|'.join(a.index[order[idx]]),'|'.join(map(str,w)),res,err,gap])
            zz.append(z)
        sc=score(xx,zz)
        if not plus:
            ref=sc.copy();old=np.array(zz)
            assert abs(raw['structural_'+typ].values-ref).max()<1.e-7
        for name,v in zip(g.formula,sc):ss.append([typ,plus,name,v])
        sta.append([typ,plus,len(a),*rank(sc,y),sum(credit(sc)!=credit(ref)),abs(old-zz).max(),abs(ref-sc).max()])
 save('ho_sites.csv','scenario add centre Al Co Ho active weights residual error margin',centres,record)
 save('ho_pairs.csv','scenario add sites C hit2 changed_pairs max_centre max_score',sta,record)
 save('ho_predictions.csv','scenario add formula score',ss,record)
 print('Ho2Al17 tests',len(sta),'min margin',min(v[-1]for v in centres),'changed pairs',sum(v[5]for v in sta))
if __name__=='__main__':
 if '--register'in sys.argv:lock(True)
 else:evaluate('--record'in sys.argv)
