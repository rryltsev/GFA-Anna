from init import *
import numpy as np
from math import comb
from scipy.spatial.distance import cdist
from sklearn.metrics import roc_auc_score,average_precision_score
import bench
xyz=['a','b','c']
def hit(n,p,k):return 1-comb(n-p,k)/comb(n,k)
def stats(v,y):
 # Coalesce only numerical equality. Preserve relative resolution for small Rc.
 idx=np.argsort(v,kind='stable');r=v[idx]
 breakpoints=np.r_[True,~np.isclose(r[1:],r[:-1],rtol=1e-10,atol=1e-12*max(abs(r).max(),1.e-25))]
 rank=np.empty(len(v),int);rank[idx]=np.cumsum(breakpoints)
 R=rank;out={}
 kpositive=y.max()>0
 if kpositive:
  win=(y==y.max())
  first=R[win].min();less=(R<first).sum();m=(R==first).sum();p=((R==first)&win).sum()
  out.update(first_min=less+1,first_max=less+m-p+1,first_E=less+(m+1)/(p+1))
  if win.min()!=win.max():
   out.update(auc=roc_auc_score(win,-R),ap=average_precision_score(win,-R))
 else:win=np.zeros(len(v),bool)
 for k in [1,3]:
  cut=R[idx[k-1]];sure=R<cut;eq=R==cut;need=k-int(sure.sum());n=int(eq.sum())
  out['hit'+str(k)]=1 if win[sure].any() else hit(n,int(win[eq].sum()),need)
  out['max'+str(k)]=sum(1 if (y[sure]>=t).any() else hit(n,int((y[eq]>=t).sum()),need) for t in range(1,int(y.max())+1))
 return out,rank
def calc():
 for m in ['prediction_hashes.json','protocol.json']:
  obj=json.loads(Path(m).read_text(encoding='utf8'))
  assert all(sha(k)==v for k,v in obj.get('inputs',obj).items())
 d=pd.read_csv('scores.csv').merge(pd.read_csv('data/obs.csv'),on='id',validate='many_to_one')
 centers=pd.read_csv('centers.csv')
 res=[];cl=[];candidates=[];samples=[]
 alni=d[(d.series=='AlNi')&(d.run=='base')];almn=d[(d.series=='AlMn')&(d.run=='base')]
 common=alni[xyz+['phase']].merge(almn[xyz+['phase']],on=xyz,suffixes=('_Ni','_Mn'))
 csv('matched.csv',common)
 for (run,series),g in d.groupby(['run','series']):
  sysid=g.system.iloc[0];rod=series=='P'
  subsets={'primary':g.dropna(subset=['y'])}
  if run=='base':
   if rod or series=='Zr':subsets['alt']=g.assign(y=g.alternative)
   if rod:subsets['line']=g[g.src.str.contains('Table 1')]
   if series=='AlNi':
    subsets['remove_87_2_11']=g[~((g.a==87)&(g.b==2))]
    subsets['Al88']=g[g.a==88]
   if series in ['AlNi','AlMn']:
    subsets['AMorAC']=g.assign(y=(g.phase!='CR').astype(float))
    subsets['matched']=g.merge(common[xyz],on=xyz)
    subsets['shared_box']=g[g[xyz].ge(pd.concat([alni[xyz].min(),almn[xyz].min()],axis=1).max(axis=1)).all(axis=1)&g[xyz].le(pd.concat([alni[xyz].max(),almn[xyz].max()],axis=1).min(axis=1)).all(axis=1)]
  for subset,x in subsets.items():
   y=x.y.to_numpy()
   at=x[xyz].to_numpy()
   success=y==y.max() if y.max()>0 else np.zeros(len(y),bool)
   ex=dict(run=run,series=series,subset=subset,n=len(x),p=int(success.sum()))
   if run=='base':samples.append({**ex,**x.phase.value_counts().to_dict()})
   if subset=='primary' and series!='Pcut':
    labels={'isBMG':x.isBMG==1}
    if x.RFclass.notna().all():
     for t in [.4,.5,.6]:labels['RFclass'+str(t)]=-x.RFclass>=t
    for m,yes in labels.items():
     cl.append(dict(**ex,model=m,positive=int(sum(yes)),tp=sum(yes&success),fp=sum(yes&~success),fn=sum(~yes&success),tn=sum(~yes&~success)))
   med=cdist(at,at,metric='cityblock')*.5
   L=med.sum(axis=1);inds=np.flatnonzero(np.isclose(L,L.min(),rtol=1e-12))
   for m,options in [('Random',[np.zeros(len(y))]),('Medoid',med[inds])]:
    sums=[stats(v,y)[0] for v in options]
    res.append(dict(**ex,model=m,rule='direct',**{k:np.mean([r[k] for r in sums]) for k in sums[0]}))
   for _,c in centers[(centers.system==sysid)&(centers.run==run)].iterrows():
    m=c.model;center=c[xyz].to_numpy(float)
    dist=bench.distance(at,center)
    extra=dict(d=dist[success].min() if success.any() else np.nan,nearest=dist.min())
    for rule,col in [('direct',m),('proximity','dist_'+m)]:
     zz,rank=stats(x[col].to_numpy(),y)
     res.append(dict(**ex,model=m,rule=rule,**extra,**zz))
     if subset=='primary' and run=='base' and rule=='direct':
      for ind in np.argsort(rank)[:]:
       if rank[ind]>3 and not (success[ind] and series in ['AlNi','P']):continue
       candidates.append(dict(series=series,model=m,rank_group=rank[ind],id=x.id.iloc[ind],a=at[ind,0],b=at[ind,1],c=at[ind,2],y=y[ind],phase=x.phase.iloc[ind],score=x[col].iloc[ind]))
 csv('metrics.csv',res);csv('gates.csv',cl);csv('selected.csv',candidates);csv('summary.csv',samples)
def screen():
 import collections
 c=collections.defaultdict(lambda:collections.defaultdict(set))
 for row,q in lb():c[row['chem']][tuple(sorted(q.items()))].add(row['phase'])
 rows=[]
 for k,z in c.items():
  if len(z)<10 or any(len(v)!=1 for v in z.values()):continue
  am=sum('AM' in v for v in z.values())
  rows.append(dict(system=k,n=len(z),AM=am,share=am/len(z)))
 csv('screen.csv',sorted(rows,key=lambda r:r['share']))
if __name__=='__main__':
 calc();screen()

