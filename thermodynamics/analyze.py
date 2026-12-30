"""Reproduce diagnostic results using chapter 1 revision from 29.12.2026.
Python 3.11+, pandas, numpy. This is an audit of nominal temperatures, NOT a validation of source labels."""
from pathlib import Path
import numpy as np, pandas as pd, re, hashlib, itertools
P=Path(__file__).resolve().parent; IN=P/'input'; OUT=P/'output'; OUT.mkdir(exist_ok=True)
a=pd.read_csv(IN/'appendix.csv')
a.loc[a['sys']=='Ag-Cu-Ga','ref']='[403]'
a['block']=np.select([a.idx<=278,a.idx<=435],['FORM','BIN'],default='TERN')
flag=[]
for r in a.itertuples():
 reason=[]
 if r.ref=='[91]' and 'Si' not in r.form:reason.append('silicides vs non-silicide')
 if r.ref=='[209]' and r.sys not in ['Ni-Zr','Cu-Ni-Zr']:reason.append('outside Ni-Zr and Cu-Ni-Zr')
 if r.ref=='[38]' and r.sys=='Mg-Sn':reason.append('Cu-Sn vs Mg-Sn')
 if r.ref=='[396]' and r.sys=='Y-Al-Ga':reason.append('Gd vs Y')
 if r.ref=='[403]' and r.sys=='In-Sb':reason.append('unresolved old [403]; new [403] is Ag-Cu-Ga')
 flag.append('|'.join(reason))
a['flag']=flag
a['absM']=a.em.abs();a['absG']=a.eg.abs();a['D']=a.absG-a.absM
a.to_csv(OUT/'references.csv',index=False)
b=a[a.eg.notna()&a.em.notna()].copy()
print('flags',a.groupby('flag').size(),b.groupby('flag').size())
rng=np.random.default_rng(29122026)
res=[];los=[];wt=[]
for block,bb in b.groupby('block'):
 for test,d in [('as_printed',bb),('remove_flags',bb[bb.flag=='']),('multi',bb[bb['sys'].map(bb['sys'].value_counts())>1])]:
  tab=d.groupby('sys').agg(n=('idx','size'),M=('absM','mean'),G=('absG','mean'),D=('D','mean'))
  vals=tab.D.to_numpy(); n=tab.n.to_numpy()
  take=rng.integers(0,len(vals),size=(30000,len(vals)))
  for w,wts in [('point',n),('system',np.ones(len(n)))]:
   samp=np.average(vals[take],axis=1,weights=wts[take]);lo,hi=np.quantile(samp,[.025,.975])
   loo=(np.sum(vals*wts)-vals*wts)/(wts.sum()-wts)
   res.append([block,test,w,len(d),len(vals),np.average(tab.M,weights=wts),np.average(tab.G,weights=wts),np.average(vals,weights=wts),lo,hi,min(loo),max(loo)])
   if test=='as_printed':
    for k,v in zip(tab.index,loo):los.append([block,w,k,v])
  if test=='as_printed':
   for k,row in tab.iterrows():wt.append([block,k,*row.tolist(),row.n*row.D/sum(n)])
r=pd.DataFrame(res,columns='block test weight n k M G G_minus_M lo hi loo_min loo_max'.split());print(r.round(4).to_string(index=False));r.to_csv(OUT/'bootstrap.csv',index=False)
pd.DataFrame(los,columns='block weight excluded G_minus_M'.split()).to_csv(OUT/'leave_one_out.csv',index=False)
pd.DataFrame(wt,columns='block system n mae_M mae_G diff contribution'.split()).to_csv(OUT/'system_effects.csv',index=False)
# Activities in the order Me, Zr, Al. At a pure vertex the logarithm of zero is undefined.
t=pd.read_csv(IN/'activities.csv');R=.00831446261815324
t['xMe']=t.shareMe*(1-t.xAl);t['xZr']=(1-t.shareMe)*(1-t.xAl)
X=t[['xMe','xZr','xAl']].values; A=t[['aMe','aZr','aAl']].values
t['Gmix']=R*t['T']*(X*np.log(A)).sum(axis=1);t['Gideal']=R*t['T']*(X*np.log(X)).sum(axis=1);t['Gex']=t.Gmix-t.Gideal
t.to_csv(OUT/'Gibbs.csv',index=False);ls=[]
for me,zz in t.groupby('Me'):
 for i,j in itertools.permutations(zz.index,2):
  dist=R*t.at[i,'T']*np.dot(X[j],np.log(A[j]/A[i]))
  ls.append([me,t.at[i,'shareMe'],t.at[i,'xAl'],t.at[j,'shareMe'],t.at[j,'xAl'],dist])
l=pd.DataFrame(ls,columns='Me cutA xAlA cutB xAlB TPD'.split())
l.to_csv(OUT/'TPD.csv',index=False)
for key,row in l.groupby('Me'):
 for filt in [row,row[row.cutA==row.cutB]]:
  print(key,len(filt),(filt.TPD<-.1).sum(),(filt.TPD<-1).sum(),filt.loc[filt.TPD.idxmin()].to_dict())
print(t[t.xAl.isin([.3,.4])].round(4).to_string(index=False))
# G interaction parameters in J/mol atoms: a + b*T + c*T*ln(T) + d*T**2. Order of elements as in TDB.
base={'Al-Cu':[(-66622,8.1),(46800,-90.8,10),(-2812,0)],
 'Al-Zr':[(-125000,35),(-10000,5.57),(15750,0)],
 'Cu-Ni':[(12048.61,1.29893),(-1861.61,.94201)],
 'Cu-Zr':[(-61685.53,11.29235),(-8830.66,5.04565)],
 'Ni-Zr':[(-232280.21,74.1438,0,-.01384),(-88738.49,47.3991,0,-.003548),(23758,-14.9104)],
 'Al-Ni':[(-207109.28,41.31501),(-10185.79,5.8714),(81204.81,-31.95713),(4365.35,-2.51632),(-22101.64,13.16341)]}
altern={'Cu-Zr':[(-66571.3,17.86),(6344.7,.24),(-16141,9.3)],'Ni-Zr':[(-200450,10.35),(-42925,3.58),(-34000,32.37)]}
def excess(x,T,p,kind='H'):
 v=0.
 for ij,cs in p.items():
  i,j=ij.split('-');u,w=x.get(i,0),x.get(j,0)
  for nu,q in enumerate(cs):
   aa,bb,cc,dd=(list(q)+[0,0])[:4];h=aa-cc*T-dd*T*T;g=aa+bb*T+cc*T*np.log(T)+dd*T*T
   v+=u*w*(u-w)**nu*(h if kind=='H' else g)
 return v/1000
o=[];s=[]
for row in a[a['sys'].isin(['Al-Ni-Zr','Al-Cu-Zr','Cu-Ni-Zr'])].itertuples():
 x={i:float(k) for i,k in re.findall(r'([A-Z][a-z]?)([0-9.]+)',row.form)}
 z=sum(x.values());assert abs(z-1)<.002 and len(x)==3;x={i:v/z for i,v in x.items()};T=row.temp;dt=.02
 u=[row.idx,row.sys,row.form,z,T,row.exp,row.m,row.g]
 for p in (base,base|altern):
  h=excess(x,T,p)
  check=excess(x,T,p,'G')-T*(excess(x,T+dt,p,'G')-excess(x,T-dt,p,'G'))/(2*dt);assert abs(check-h)<1e-6
  u.append(h)
 o.append(u)
d=pd.DataFrame(o,columns='idx system composition sum_x T ref M G C2 C2_alt'.split());assert len(d)==266
d.to_csv(OUT/'ternary.csv',index=False)
for key,zz in list(d.groupby('system'))+[('ALL',d)]:
 for name in ['M','G','C2','C2_alt']:
  e=zz[name]-zz.ref;s.append([key,name,len(zz),abs(e).mean(),np.sqrt(np.mean(e**2)),e.mean(),abs(e).max()])
r=pd.DataFrame(s,columns='system model n MAE RMSE bias max'.split());r.to_csv(OUT/'ternary_scores.csv',index=False);print(r.round(4).to_string(index=False))
