from init import *
import numpy as np,bench
from scipy.spatial import ConvexHull
from itertools import combinations
def verify():
 x=['a','b','c']
 d=pd.read_csv('scores.csv').query("run=='base'").merge(pd.read_csv('data/obs.csv'),on='id')
 r=pd.read_csv('roots.csv')
 assert d.id.is_unique and np.allclose(d[x].sum(axis=1),100)
 c=pd.read_csv('centers.csv').query("run=='base'")
 m=pd.read_csv('metrics.csv').query("run=='base' and rule=='direct' and subset=='primary'")
 assert not m.loc[m.series.isin(['AlMn','Fe']),'d'].notna().any()
 good=r[r.valid];assert good[['residual','residual_abs']].max().max()<1e-6 and good.stable_sign.all()
 counts=good.groupby(['system','table','starts']).size().reset_index(name='n')
 assert (counts.n==np.where(counts.system=='Ag',1,6)).all() and len(counts)==28
 for s in ['AlNi','AlMn']:
  a=pd.read_csv('sources/cases.csv').query("system==@sysname",local_dict={'sysname':'AlCo'+s[2:]})
  z=d[d.series==s]
  assert sorted(map(tuple,a[['Al','Co','X','phase']].values))==sorted(map(tuple,z[x+['phase']].values))
 f=pd.read_csv('sources/Ruschel_table_4_1.csv').query('included==1')
 p=d[d.series=='P'].copy()
 assert sorted(map(tuple,f[['Ni','Nb','P','dc_mm']].round(5).values))==sorted(map(tuple,p[x+['y']].round(5).values))
 assert p.y.value_counts().to_dict()=={2:5,3:7,4:10,5:1}
 for i in [1,2]:
  t=c[(c.system=='P')&(c.model=='T'+str(i))].iloc[0]
  assert np.allclose(p['T'+str(i)],p.a-t.raw_a)
  assert (p.a<59.2).sum()==3
 actual=[];widths=[]
 for s in ['Fe','Co']:
  e=SYS[s];z=d[d.series==s].copy()
  ref=pd.read_csv('sources/'+''.join(e)+'_scans.csv')
  assert np.max(abs(z[x].values-ref[e].values))<.0011
  z['q']=ref.q_width_A_inv.to_numpy()
  assert ((z.q>.57)==z.y).all()
  points=z[x].to_numpy();frac=ConvexHull(points[:,:2]).volume/5000
  widths.append(dict(system=s,n=len(z),positive=int(sum(z.y)),max_q=z.q.max(),area_hull_fraction=frac))
  for method in ['H','P_HS','P_HSS','Rc','T1','T2']:
   sub=z.sort_values(method).iloc[:3]
   for j,(_,a) in enumerate(sub.iterrows()):
    actual.append(dict(system=s,model=method,order=j+1,id=a.id,a=a.a,b=a.b,c=a.c,q=a.q,AM=a.y,d_center=a['dist_'+method]))
 csv('films.csv',actual);csv('widths.csv',widths)
 for s in ['AlNi','P','Co','Zr']:
  z=d[(d.series==s)&d.y.notna()]
  for model in ['P_HSS','T1','T2','Rc']:
   rec=m[(m.series==s)&(m.model==model)].iloc[0]
   yes=z.y==z.y.max()
   v=z.loc[yes,model].min()
   assert abs(rec.first_min-1-sum(z[model]<v-1.e-9*abs(v)))<1.e-6
   if s=='P':
    assert rec.max3==z.sort_values(model).iloc[:3].y.max()
  if s in ['AlNi','P']:
   mx=np.array([max(t) for t in combinations(z.y,3)])
   rand=m[(m.series==s)&(m.model=='Random')].iloc[0]
   assert np.allclose([mx.mean(),(mx==z.y.max()).mean()],[rand.max3,rand.hit3])
 ni=d[(d.series=='AlNi')&(d.a==88)]
 assert ni.nsmallest(2,'P_HSS').b.to_list()==[4,5]
 assert np.allclose(ni[ni.b<=4].T2,ni.T2.min())
 assert len(pd.read_csv('matched.csv'))==13
 assert len(pd.read_csv('screen.csv'))==107
 write('validation.json',dict(status='OK',n_roots=int(len(good)),max_residual=good.residual.max(),max_absolute=good.residual_abs.max(),distinct_sources=['LB vs local Citrine','Ruschel Table 4.1 transcription vs calculations','Ren repository vs matminer'],film_stats=widths))
if __name__=='__main__':verify()

