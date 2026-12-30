"""Exploratory paired proposals on the ternary simplex. Run from this folder."""
from equations import *
from scipy.optimize import linear_sum_assignment
from itertools import product
def scan(s,keys,seeds):
    out=[]
    for key in keys:
        for i in range(3):
            q=Eq(s,key,i)
            out.extend(q.diagnose(c) for c in q.solve(seeds))
    return out

def roots(m):
    r=pd.DataFrame(scan(m,['A0'],starts(22))).query('accepted==1').sort_values('P').reset_index(drop=True)
    r['mark']=r.ref+r.side.map({'rich':'+','poor':'-'});r['rank']=np.arange(len(r))+1
    assert len(r)==r.mark.nunique()==6 and r.res.max()<1e-6
    return r
def pp(z):return np.stack(z['at'].map(parse))
def pairorder(a,b):
    if a.startswith('<') and b.startswith('<'):return 0
    if a.startswith('<'):return -int(float(a[1:])<=float(b))
    if b.startswith('<'):return int(float(b[1:])<=float(a))
    return np.sign(float(a)-float(b))
def observations():
    for (s,i),g in read('observations').groupby(['system','series'],sort=False):
        if len(g)<2 or g.D.isna().any() or g.kind.iloc[0] in ('ribbon','ambiguous','anchor'):continue
        d=np.array([-1 if x.startswith('<') else float(x) for x in g.D])
        assert all(not x.startswith('<') or float(x[1:])<=d.max() for x in g.D)
        yield s,i,g,d
def metric(pred,g,d):
    x=pp(g)
    errs=dist(pred[:,None,:],x[None,:,:]).min(0)
    closest=abs(errs-errs.min())<1e-7
    pairs=[p*np.sign(np.round(errs[j]-errs[i],7)) for i,j in combinations(range(len(x)),2) if (p:=pairorder(g.D.iloc[i],g.D.iloc[j]))]
    return dict(distance=errs[d==d.max()].min(),C=(1+np.mean(pairs))/2,pairs=len(pairs),hit5=int(errs[d==d.max()].min()<=5+1.e-7),
         maxD=max(d),chosen=' | '.join(g['at'][closest]),chosen_D=' | '.join(g.D[closest]),top_any=int((d[closest]==max(d)).any()),top_all=int((d[closest]==max(d)).all()))
def compare(roots_by_system,tag):
    printed=read('candidates')
    matches=[];series=[];pred={}
    for s,r in roots_by_system.items():
        x=pp(r)
        pred[s]={'rank2':x[[1]],'rank1':x[[0]],'rank12':x[:2],'six':x}
        for key,g in printed[printed.system==s].groupby('map'):
            y=pp(g)
            dm=dist(x[:,None,:],y[None,:,:])
            ii,jj=linear_sum_assignment(dm)
            for i,j in zip(ii,jj):
                z=g.iloc[j]
                matches.append(dict(system=s,map=key,mark=r.iloc[i].mark,branch=z.branch,selected=z.chosen,old=z['at'],new=r.iloc[i]['at'],d=dm[i,j],rank=i+1))
    write(tag+'_matching',matches)
    obs=list(observations());universe=sorted({s for s,*_ in obs})
    for s,i,g,d in obs:
        m=System(s)
        # Align on radius order, estimate a transfer template from the six other systems, without diameters.
        others=[z for z in universe if z!=s]
        def aligned(z):
            mz=System(z)
            order=np.argsort(-mz.r)
            row=roots_by_system[z]
            return np.stack([parse(row[(row.ref==mz.el[k])&(row.side==side)]['at'].iloc[0])[order] for side in ('rich','poor') for k in order])
        avg=np.mean([aligned(z) for z in others],0)[:,np.argsort(np.argsort(-m.r))]
        methods=dict(pred[s],template12=avg[np.argsort(m.P(avg))[:2]],mask_mean=pp(g).mean(0,keepdims=True))
        for key,p in methods.items():
            row=metric(p,g,d)
            series.append(dict(system=s,series=i,method=key,n=len(g),**row))
    q=pd.DataFrame(series);write(tag+'_detail',q)
    assert q[q.method=='rank12'].pairs.sum()==1033
    for s in [None,*universe]:
        d=q[q.system!=s]
        z=d.groupby(['system','method'])[['distance','C']].mean().groupby('method').mean()
        z[['hits5','best_any','best_all']]=d.groupby('method')[['hit5','top_any','top_all']].sum()
        z['C_pooled']=d.assign(v=d.C*d.pairs).groupby('method').v.sum()/d.groupby('method').pairs.sum()
        if s is None:print(z.round(4).to_string())
        z['excluded']=s or 'none'
        if s is None:allz=[z.reset_index()]
        else:allz.append(z.reset_index())
    write(tag+'_summary',pd.concat(allz))
def main():
    rr={s:roots(System(s)) for s in systems}
    write('A0_roots',pd.concat(rr.values()))
    compare(rr,'A0')
if __name__=='__main__':main()
