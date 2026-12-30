from pathlib import Path
import pandas as pd, numpy as np, json,re,itertools,math
from functools import reduce
from fractions import Fraction
from scipy.stats import pearsonr
out=Path(__file__).resolve().parent
p=out.parent/'input'
ap=pd.read_csv(p/'appendix.csv')
q=pd.read_csv(p/'pairs.csv').set_index('id')
d=json.loads((p/'detailed_results.json').read_text(encoding="utf8"))
df=pd.read_csv(p/'fm_points.csv');dd=df.set_index(['model','key'])
A=96.48533212;R=.008314462618; ref=[]; rows=[]
for i,v in enumerate(d):
 if v['status']!='success':continue
 key=v['benchmark_id']; name=v['model']; mix=v['property_block']=='mixing'; c=v['composition']
 cc=v['components'];T=q.loc[key,'T']
 x={k:Fraction(t or '1') for k,t in re.findall('([A-Z][a-z]?)([0-9.]*)',c)};sx=sum(x.values());x={k:t/sx for k,t in x.items()}
 en={};h={};cst={};tim={}
 for k,it in cc.items():
  f=1 if k==c else -float(x[k])
  e=it['avg_potential_energy_eV_per_atom' if mix else 'energy_eV_per_atom'];u=e*A
  hh=it.get('avg_enthalpy_kJ_per_mol',u);h[k]=hh;en[k]=u
  z=hh-u-(1.5*R*T if mix else 0);cst[k]=f*z
  tim[k]=it['time']
  ref.append((name,key,v['system'],T,k,int(k!=c),f,e,u,hh,z,z/(1.5*R) if mix else 0,f*z,it['time'],it['steps'],it.get('n_frames')))
 dm=lambda y:y[c]-sum(float(r)*y[k]for k,r in x.items())
 H=dm(h);U=dm(en)
 if not mix:H=H*96.485/A
 assert abs(H-dd.loc[(name,key),'h'])<1e-8 and abs(H-v['calculated_value_kJ_per_mol_atom'])<1e-8
 N=math.lcm(*[f.denominator for f in x.values()])
 rows.append((name,key,v['system'],T,c,N,float(q.loc[key,'eg1']),float(q.loc[key,'m']),H,U,cst[c],sum(cst.values())-cst[c],v['total_time_seconds'],tim[c],min(it.get('n_frames',301)for it in cc.values())))
r=pd.DataFrame(ref,columns='model key sys T species pure fraction e_atom U H offset apparent_dT contrib time steps nframes'.split())
D=pd.DataFrame(rows,columns='model key sys T comp Nmin exp M H U target_KPV ref_KPV time target_time minframes'.split())
def save(d,n):d.to_csv(out/(n+'.csv'),index=True)
save(r,'components')
R0=r[(r.pure==1)&r.nframes.notna()].copy()
W=R0.groupby(['model','species','T']).agg(n=('H','size'),dH=('H',np.ptp),dU=('U',np.ptp),meanH=('H','mean'),meanU=('U','mean'),sH=('H','std'),sU=('U','std'),sKPV=('offset','std'),dKPV=('offset',np.ptp),t=('time','mean'))
save(W,'replicates')
print('Pure GRACE');print(W.loc['GRACE'].round(3).to_string())
P=r[(r.nframes.notna())].copy()
for method in ['H','U']:
 P['mean'+method]=P.groupby(['model','species','T'])[method].transform('mean')
 P['pool'+method]=P['fraction']*P['mean'+method]
 P['med'+method]=P['fraction']*P.groupby(['model','species','T'])[method].transform('median')
M=D[D.key.str.startswith(('BIN','TERN'))].copy().set_index(['model','key'])
for c in ['poolH','poolU','medH','medU']:M[c]=P.groupby(['model','key'])[c].sum()
M=M.reset_index().join(q.g0,on='key');G=M[M.model=='GRACE'].copy().set_index('key');G['dB_A']=G.H-G.g0;G['dU_A']=G.U-G.g0;G['dH_U']=G.H-G.U;G['dH_pool']=G.H-G.poolH
save(G,'grace')
print(G[['comp','Nmin','exp','g0','H','U','poolH','poolU','target_KPV','ref_KPV','dB_A','dH_U','dH_pool']].round(3).to_string())
for s,g in [('all',G),('BIN',G.iloc[:10]),('TERN',G.iloc[10:])]:
 print(s)
 for c in ['H','U','poolH','poolU','medH','medU','g0','M']:
  print(c,'MAE(*,exp) %.3f MAE(*,A) %.3f RMSE(*,A) %.3f'%(abs(g[c]-g.exp).mean(),abs(g[c]-g.g0).mean(),np.mean((g[c]-g.g0)**2)**.5))
 for c in ['dH_U','dH_pool','ref_KPV','target_KPV']:
  print(c,'corr(*,dB-A) %.3f varFrac %.3f'%(pearsonr(g[c],g.dB_A).statistic,np.dot(g[c],g.dB_A)/np.dot(g.dB_A,g.dB_A)))
def order(yy,exp):
 q=list(itertools.combinations(range(len(yy)),2))
 return sum(int((yy[i]-yy[j])*(exp[i]-exp[j])>0)for i,j in q),int(np.argmin(yy)==np.argmin(exp) and len(yy)>1)
def score(df,target):
 vals={'mae':abs(df[target]-df.exp).mean(),'rmse':((df[target]-df.exp).pow(2).mean())**.5,'max':abs(df[target]-df.exp).max(),'bias':(df[target]-df.exp).mean()}
 vals['ord'],vals['minima']=np.sum([order(g[target].values,g.exp.values) for s,g in df.groupby('sys')],axis=0)
 return vals
allmods=['GRACE','MatterSim','MACE','ORB','SevenNet']
summ=[]
for model in allmods:
 t=M[M.model==model]
 for target in ['H','U','poolH','poolU','medH','medU']+(['g0','M'] if model=='GRACE'else []):summ.append(dict(model=model,target=target,**score(t,target)))
summ=pd.DataFrame(summ);print(summ.round(3).to_string(index=False));save(summ,'scores')
hyb=[]
for gname,groups in [('point',G.index),('system',G.sys.unique())]:
 j=np.arange(2**len(groups)); mask=np.array([((j>>e)&1).astype(bool)for e in range(len(groups))]).T
 if gname=='system':mask=mask[:,[list(groups).index(s)for s in G.sys]]
 values=np.where(mask,G.H.values[None],G.g0.values[None]);exp=G.exp.values
 ranks=0;mins=0
 for name,v in G.groupby('sys'):
  if len(v)<2:continue
  ix=[G.index.get_loc(key)for key in v.index]
  for k,l in itertools.combinations(ix,2):ranks=ranks+((values[:,k]-values[:,l])*(exp[k]-exp[l])>0).astype(int)
  mins=mins+(values[:,ix].argmin(axis=1)==exp[ix].argmin()).astype(int)
 losses=np.abs(values-exp[None]);mae=losses.mean(axis=1);rmse=(losses**2).mean(axis=1)**.5;mx=losses.max(axis=1)
 print('hybrid',gname,'N',len(mae),'mae min/max',mae.min(),mae.max(),'ord',np.unique(ranks,return_counts=True),'minima',np.unique(mins,return_counts=True),'mx',mx.min(),mx.max())
 if gname=='system':save(pd.DataFrame(np.c_[mask[:,[0,3,6,9,10,13]],mae,rmse,mx,ranks,mins],columns=list(groups)+['mae','rmse','max','ranks','mins']),'hybrids_by_system')
pooled=[];var=[]
for model in allmods:
 t=M[M.model==model]; cs=P[P.model==model]
 for sys,g in t.groupby('sys'):
  y=g.H.values; E=g.exp.values; corr=cs[(cs.sys==sys)&(cs.pure==1)].pivot(index='key',columns='species',values='fraction').loc[g.key]
  pure=cs[(cs.sys==sys)&(cs.pure==1)].pivot(index='key',columns='species',values='H').loc[g.key]
  mix=cs[(cs.sys==sys)&(cs.pure==0)].set_index('key').loc[g.key].H.values
  for k,row in enumerate(itertools.product(*[range(len(g)) for c in pure.columns])):
   vv=np.array([pure.iloc[v,i] for i,v in enumerate(row)])
   v=mix+corr.values@vv
   rank,mins=order(v,E);pooled.append([model,sys,'/'.join(np.array(g.key)[list(row)]),abs(v-E).sum(),abs(v-E).max(),rank,mins])
  for i,col in enumerate(pure.columns):
   var.append([model,sys,col,len(g),np.ptp(pure[col]),corr[col].abs().max()*np.ptp(pure[col])])
sel=pd.DataFrame(pooled,columns='model sys ref sae max rank minima'.split());save(sel,'refchoice')
for m,g in sel.groupby('model'):
 v=g.groupby('sys')[['sae','rank','minima']];mn=v.min().sum();mx=v.max().sum()
 print(m,'shared refs [mae,rank,min]',np.round(mn.values/[16,1,1],3),np.round(mx.values/[16,1,1],3))
print(sel[sel.model=='GRACE'].groupby('sys').agg({'sae':['min','max'],'rank':['min','max'],'minima':['min','max']}).round(3))
V=pd.DataFrame(var,columns='model sys species n spreadH maxeffect'.split());save(V,'sensitivity_pure');print(V[V.model=='GRACE'].round(3).to_string(index=False))
def cost(m,keys,special=[]):
 z=P[(P.model==m)&(P.key.isin(keys)|P.species.isin(special))];z=z.groupby(['species','T']).time.mean()
 return len(z),z.sum()/3600
for m in allmods:
 print(m,'cost for packs')
 for keys in [['BIN-03'],['BIN-03','TERN-03'],['BIN-03','TERN-03','BIN-06','BIN-09'],['BIN-03','TERN-03','BIN-06','BIN-09','TERN-05','TERN-06'],G.index]:
  print(len(keys),cost(m,keys))
print('pure Zr,Ni 3Ts',P[(P.model=='GRACE')&(P.species.isin(['Zr','Ni','Ti']))&(P.pure==1)].groupby(['species','T']).time.mean()/3600)
Qout=[]
cases={'refs6':['Ni1873','Zr1873','Zr1373','Zr1565','Ti2000','Ni1565'],'CuZr3':['BIN-04','BIN-05','BIN-06'],'pilot6':['BIN-03','BIN-04','BIN-05','BIN-06','BIN-09','TERN-03'],'pilot8':['BIN-03','BIN-04','BIN-05','BIN-06','BIN-09','TERN-03','TERN-05','TERN-06'],'full16':list(G.index)}
for model in allmods:
 base=P[P.model==model]
 for kind,ix in cases.items():
  if kind=='refs6':z=base[(base.species+base['T'].astype(int).astype(str)).isin(ix)]
  else:z=base[base.key.isin(ix)]
  Z=base.groupby(['species','T']).time.mean().loc[z.groupby(['species','T']).size().index]
  Qout.append([kind,model,len(Z),Z.sum()/3600,3*Z.sum()/3600,Z.sum()*8/3600,Z.sum()*13/3600])
w=pd.DataFrame(Qout,columns='set model states h30k h3x30k h3x80k h3x130k'.split());save(w,'timings');print(w[w.model.isin(['GRACE','MatterSim'])].round(3).to_string())
save(M,'all_mixing')
extras=[]
for _,v in M[M.model=='GRACE'].iterrows():
 y=P[(P.model=='GRACE')&(P.key==v.key)&(P.pure==1)];x=-y.fraction.to_numpy()
 for n in [500,1000,2000]:
  k=np.floor(n*x).astype(int);delta=n-sum(k)
  if delta:k[np.argsort(-(n*x-k))[:delta]]+=1
  extras.append([v.key,v.comp,n,','.join(str(a)for a in k),max(abs(x-k/n)),np.dot(x-k/n,y.H.to_numpy())])
save(pd.DataFrame(extras,columns='key comp N counts maxdx dH_if_counts'.split()),'discrete')
f=ap[ap.idx>278].copy();f['sumx']=f.form.map(lambda x:sum(float(t or '1')for _,t in re.findall('([A-Z][a-z]?)([0-9.]*)',x)));save(f[abs(f.sumx-1)>1e-8],'nonunit')
print('MACE n=1:',P[P.nframes==1].to_string(index=False))
