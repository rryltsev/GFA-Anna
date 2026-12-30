from pathlib import Path
import pandas as pd
import numpy as np
import itertools
p=Path(__file__).resolve().parent
d=p.parent/'strategy'
b=pd.read_csv(d/'data'/'observations.csv',dtype={'D':str})
a=pd.read_csv(d/'data'/'candidates.csv')
w=pd.read_csv(d/'results'/'sector_roots.csv')
o=pd.read_csv(d/'results'/'A0_roots.csv')
P=pd.read_csv(d/'results'/'P_detail.csv')
for q in [a,b,w,o,P]:
 q['x']=q['at'].apply(lambda z:np.array(list(map(float,z.split('/')))))
 assert all(abs(z.sum()-100)<1e-6 for z in q.x)
def order(s,t):
 if s.startswith('<'):
    if t.startswith('<') or float(t)<float(s[1:]):return 0
    return -1
 if t.startswith('<'):return -order(t,s)
 return np.sign(float(s)-float(t))
def preds(s,k):
 if k=='P': return P[P.system==s].x.iloc[:1].tolist()
 m=k[:-1];r=k[-1]
 if m in ['Gallego','Toop']:
  q=a[(a.system==s)&((a['map']==m)| (not s.startswith('Zr')))].sort_values('P')
 elif m=='A0':q=o[o.system==s].sort_values('P')
 else:q=w[(w.system==s)&(w['mode']==m)].sort_values('P')
 assert len(q)==6
 return q.x.iloc[1:2].tolist() if r=='s' else q.x.iloc[:2].tolist()
methods=['P']+[i+j for j in ['s','d'] for i in ['Gallego','Toop','A0','alpha','third']]
def calc(q):
 # For ternary compositions, half of L1 is exactly the largest absolute difference.
 items=[]
 for (s,i),z in q.groupby(['system','series'],sort=False):
    if len(z)<2 or z.D.isna().any() or z.kind.iloc[0] in ['ribbon','anchor','ambiguous']:continue
    m=z[z.D.apply(lambda x:not x.startswith('<'))].D.astype(float).max()
    leader=np.array([not x.startswith('<') and float(x)==m for x in z.D])
    for k in methods:
        r=preds(s,k)
        ds=np.max(np.abs(np.array(z.x.tolist())[:,None,:]-np.array(r)[None,:,:]),axis=2).min(axis=1)
        pairs=[]
        for u,v in itertools.combinations(range(len(z)),2):
            y=order(z.D.iloc[u],z.D.iloc[v])
            if y!=0:pairs.append(.5+.5*y*np.sign(round(ds[v]-ds[u],6)))
        if not len(pairs): continue
        x=ds[leader].min()
        items.append(dict(method=k,system=s,series=i,n=len(z),distance=x,hit=x<=5.0000001,pairs=len(pairs),succ=sum(pairs),C=np.mean(pairs),leader=';'.join(z['at'].values[leader]),Dmax=m))
 return pd.DataFrame(items)
def report(sub,q):
 out=[]
 for k,z in q.groupby('method',sort=False):
    r=z.groupby('system')[['distance','C']].mean()
    out.append(dict(subset=sub,method=k,S=len(r),J=len(z),N=z.n.sum(),pairs=z.pairs.sum(),d=r.distance.mean(),hits=z.hit.sum(),C=r.C.mean(),d_j=z.distance.mean(),d_n=np.average(z.distance,weights=z.n),C_j=z.C.mean(),C_p=z.succ.sum()/z.pairs.sum()))
 return pd.DataFrame(out)
if __name__=='__main__':
    q=calc(b);q.to_csv(p/'series.csv',index=False)
    sels={'all':q,'nofig':q[~q.series.isin(['HfAl_fig','HfTi_fig','Gd376','Gd377','ZrCuAl_IT2011'])],'noHF':q[~q.system.str.startswith('Hf')],'n5':q[q.n>=5],'n7':q[q.n>=7],'n10':q[q.n>=10],'noHfTiFig':q[q.series!='HfTi_fig'],'noY':q[q.series!='Y370'],'n4':q[q.n>=4],'noMixed':q[~q.series.isin(['Co304','Y370','ZrCuAl_IT2011','HfTi_fig'])],'min10pairs':q[q.pairs>=10],'primary':q[q.series.isin(['Ni290','Co303','Co306','ZrCuAl_ZI2004','HfCuAl_ZI2004','F55','F60'])]}
    for k in ['Co303','Co304']:
        raw=b.copy(); f=raw.series=='Co_conflict'
        raw.loc[f,'series']=k; raw.loc[f,'kind']='table'; sels['incl'+k]=calc(raw)
    sels['noAmbig']=calc(b[~((b['series']=='HfAl_fig')&(b['at']=='42/48/10'))])
    sels['nocensor']=calc(b[~b.D.fillna('').str.startswith('<')])
    res=pd.concat([report(k,v) for k,v in sels.items()])
    res.to_csv(p/'metrics.csv',index=False)
    print(res[((res.method.isin(['Gallegod','thirdd']))| (res.subset=='all'))].round(4).to_string(index=False))
    print(q[q.method=='thirdd'].round(4).to_string(index=False))
