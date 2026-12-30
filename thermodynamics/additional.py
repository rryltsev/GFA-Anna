from pathlib import Path
import numpy as np,pandas as pd,itertools
P=Path(__file__).resolve().parent
m=pd.read_csv(P/'input/miar.csv')
rows=[]
for what,t in [('strong',m[(m.idx>=4)&(m.idx<=11)]),('binary',m[m.idx<=11]),('all',m)]:
 for skip in [0,7,*[k for k in t.idx if k!=7]]:
  d=t[t.idx!=skip];s=abs(d.MIAR-d.ref).mean();e=abs(d.Miedema-d.ref).mean()
  rows.append([what,skip,len(d),s,e,s-e])
pd.DataFrame(rows,columns='group excluded_id n MIAR Miedema delta'.split()).to_csv(P/'output/MIAR_leave_one_out.csv',index=False)
x=np.linspace(0,1,10001)
h=x*(1-x)*(2.9628-204.88*x+537.64*x**2-335.96*x**3)
print('Al-Sm: x_min,H_min,H(.33)=',x[h.argmin()],h.min(),h[3300])
print('Gibbs-Helmholtz:',(-57.4/1450+56.1/2045)/(1/1450-1/2045))
data=pd.read_csv(P/'FM/all_mixing.csv')
q=[]
for name in ['GRACE','MACE','MatterSim','ORB','SevenNet']:
 for block in ['BIN','TERN']:
  z=data[(data.model==name)&data.key.str.startswith(block)]
  assert len(z)=={'BIN':10,'TERN':6}[block]
  q.append([name,block,len(z)]+[abs(z[v]-z.exp).mean() for v in ['H','poolH','M']])
pd.DataFrame(q,columns='model block N archive sharedH Miedema'.split()).to_csv(P/'FM/block_scores.csv',index=False)
st=pd.read_csv(P/'FM/components.csv')
st=st[(st.model=='GRACE')&(st.nframes.notna())]
assert len(st)==54
jobs=[]
for (spec,T),d in st.groupby(['species','T']):
 keys=d.key.tolist()
 tier=1 if set(keys)&{'BIN-04','BIN-05','BIN-06'} else (2 if set(keys)&{'BIN-03','BIN-09','TERN-03'} else 3)
 jobs.append([tier,spec,T,' '.join(keys),d.time.mean(),d.pure.iloc[0]])
assert len(jobs)==30
pd.DataFrame(sorted(jobs),columns='tier species T_K source_keys s_GRACE_30k pure'.split()).to_csv(P/'FM/rerun_plan.csv',index=False)
x=pd.read_csv(P/'output/references.csv')
y=pd.read_csv(P/'CALPHAD/points.csv');y=y[y.role=='main'];assert y.idx.nunique()==118
d=y.merge(x[['idx','flag']],on='idx');d['flag']=d.flag.fillna('')
rec=[]
for name,df in [('main',d),('no_red_flags',d[d.flag=='']),('sensitivity',d[(d.flag=='')&(~d.system.isin(['Al-Ti','Al-Nd','Cu-In','Ni-Zr','Al-Sc','Cu-Zr','Sn-Zn']))&(~d.idx.between(320,325))])]:
 rec.append([name,len(df),df.system.nunique()]+[(df[f'H_{p}']-df.H_ref).abs().mean() for p in ['Miedema','CALPHAD','GRACE']])
pd.DataFrame(rec,columns='test n systems Miedema CALPHAD GRACE'.split()).to_csv(P/'output/binary_filters.csv',index=False)
