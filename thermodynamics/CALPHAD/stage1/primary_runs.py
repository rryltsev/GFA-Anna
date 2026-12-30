"""Independent use of original tables. Also compare composition conventions, without assigning G or M to new state points."""
import re, numpy as np,pandas as pd,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def read(name):return pd.read_csv('input/'+name+'.csv')
def build():
 raw=[]
 for z,source,starts in [('Cu','W2000',[(76.033,0,0),(0,43.049,24.595),(39.45,20.47,11.71),(74.755,0,0),(0,29.278,32.970)]),('Al','W1999',[(84.264,0,0),(0,41.554,23.74),(0,48.405,27.56),(75.533,0,0),(0,22.726,40.206)])]:
  names=[z,'Ni','Zr']
  for j,ss in read(source).groupby('run'):
   ns=np.array(starts[j-1]);T=1565 if z=='Al' else (1566 if j==4 else 1568)
   for i,r in enumerate(ss.itertuples(),1):
    x0=ns/ns.sum();ns[names.index(r.element)]+=r.n
    x=ns/ns.sum();xm=(x+x0)/2
    y=dict(source=source,system='-'.join(names),run=j,step=i,element=r.element,n=r.n,T=T,H=r.H,x_print=r.x_print,multiphase=getattr(r,'multiphase',False),dx_mid=xm[0]-r.x_print,dx_end=x[0]-r.x_print,sign_issue=r.H>0)
    for key,y0 in [('mid',xm),('end',x)]:
     for name,xi in zip(names,y0):y[name+'_'+key]=xi
    raw.append(y)
 d=pd.DataFrame(raw)
 d['eligible']=(~d.multiphase)&(d.H.notna())&(~d.sign_issue)&(d.dx_mid.abs()<=.0015)&(d.Ni_end>0)&(d.Zr_end>0)&(d.x_print>0)&(d.x_print<1)
 return d
def link(d):
 s=read('appendix').query("sys=='Cu-Ni-Zr'").copy();assert len(s)==138
 rs=[]
 for r in s.itertuples():
  x={k:float(y) for k,y in re.findall(r'([A-Z][a-z]?)([0-9.]+)',r.form)}
  u=d[(d.source=='W2000')&((d.x_print-x['Cu']).abs()<.00001)]
  a=u[((u.H.abs()-abs(r.exp)).abs()<.001)]
  if len(a)==1:u=a
  row=dict(idx=r.idx,form=r.form,H_chapter=r.exp,match_count=len(u))
  if len(u)==1:
   v=u.iloc[0]; row.update(v.dropna().to_dict());row.update(dH=v.H-r.exp)
   for k in ['mid','end']:row['dx_'+k+'_max']=max(abs(x[q]-v[q+'_'+k]) for q in x)
  rs.append(row)
 return pd.DataFrame(rs)
def ns():
 u=read('P2014');u['Ni']=1-u.Zn-u.Sn;u['ratio']=u.Ni/(1-u.Zn)
 u['system']='Ni-Sn-Zn';u['T']=1073
 u['dxZn']=u.apply(lambda r:r.cum_Zn/(r.cum_Zn+{'A1':1.8795+16.9010,'A2':2.8002+25.3021,'B1':2.9697+16.6085,'B2':4.4554+25.2700}[r.series])-r.Zn,axis=1)
 return u
if __name__=='__main__':
 d=build();j=link(d)
 print(d.groupby(['source','run']).agg(n=('step','count'),ok=('eligible','sum'),dmax=('dx_mid',lambda x:x.abs().max()),mean=('dx_mid',lambda x:x.abs().mean()),meanend=('dx_end',lambda x:x.abs().mean())))
 print(j.groupby('run').agg(n=('idx','size'),e=('dx_mid_max','mean'),emax=('dx_mid_max','max'),e2=('dx_end_max','mean')))
 print(j.loc[(j.match_count!=1)|(j.dH.abs()>.001),['idx','form','H_chapter','H','match_count']].to_string(index=False))
 print(ns().groupby('series').agg(m=('ratio','mean'),d=('dxZn',lambda x:x.abs().max())))
 print(d[d.dx_mid.abs()>.0015][['source','run','step','dx_mid']].head(10))
