"""One-sided stability test. No dynamics. C. Zhou et al., Table 2, J/mol formula."""
from pathlib import Path
import sys, re
import numpy as np
import pandas as pd
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stage1'))
from models import gex,models
_,bs,tr,_=models['Al-Cu-Zr']
R=8.314462618
elements=['Al','Cu','Zr']
def unary(t): # GLIQ - GHSER, SGTE, 1358 < T < 2128
 return np.array([10482.370-11.253927*t+1.230622e28/t**9,
 13495.481-9.922344*t-3.64167e29/t**9,18147.69-9.080812*t+1.6275e-22*t**7])
def excess(x,t):
 return 1000*gex(dict(zip(elements,x)),t,bs,tr)
def liquid(n,t):
 s=sum(n);x=n/s
 return s*(x@unary(t)+R*t*x@np.log(x)+excess(x,t))
@lru_cache(None)
def solids(t,N):
 # sample Al fraction y on first sublattice, retain both end members
 y=np.arange(N+1)/N
 logt=t*np.log(t)
 ideal=R*t*(y*np.log(y.clip(1e-90))+(1-y)*np.log((1-y).clip(1e-90)))
 az=-88030.8-58.178*t+8.8*logt
 cz=-29672.1+1.7174*t
 data=[]
 def sub(name,a,b,A,C,l0=0,l1=0,l2=0):
  e=y*A+(1-y)*C+a*ideal+y*(1-y)*(l0+l1*(2*y-1)+l2*(2*y-1)**2)
  data.append((name,np.column_stack([a*y,a*(1-y),np.full_like(y,b)])/(a+b),e/(a+b)))
 sub('AlZr',1,1,az,cz+10000,10920.1-40.0104*t)
 sub('CuZr',1,1,az+10000,cz,-20101.2)
 sub('tau3',1,1,az+10000,cz+10000,-45540.8-19.9857*t)
 a2=-150858-78.7589*t+13.251*logt
 c2=-34276.4-4.4265*t
 sub('Al2Zr',2,1,a2,c2+15000,-257301+100.1201*t,-19000)
 sub('Cu2Zr',2,1,a2+15000,c2)
 sub('M3Zr',3,1,-182476-89.2872*t+15.576*t*np.log(t),-44941.1-2.6863*t+20000,0,-572978+21.964*t,442254.8+26.4001*t)
 for name,a,b,c,e in [('tau1',14,71,15,-3673010.1+998.9112*t),('tau2',3,6,16,-353590.2-169.8597*t),
 ('tau4',1,2,1,-193921+40.1002*t),('tau6',3,4,1,-261134.3-5.0013*t),('tau9',68,15,17,-3914083.4+470.9891*t),
 ('tau11',13,79,8,-1017161.1-643.1121*t),('Al3Zr2',3,0,2,-243045-134.8002*t+21.645*logt),
 ('Al4Zr5',4,0,5,-336727.1-293.7755*t+39.6*logt),('Al3Zr4',3,0,4,-277084.9-213.3937*t+30.8*logt),
 ('Al2Zr3',2,0,3,-187717-155.8703*t+22*logt),('Al3Zr5',3,0,5,-282402.4-252.0107*t+35.2*logt),
 ('AlZr2',1,0,2,-104004-88.9112*t+13.2*logt),('AlZr3',1,0,3,-110728-116.1706*t+17.6*logt)]:
  data.append((name,np.array([[a,b,c]])/(a+b+c),np.array([e/(a+b+c)])))
 return data
def test(x,t):
 x=x/sum(x)
 mu=np.array([liquid(x+1j*1e-20*u,t).imag/1e-20 for u in np.eye(3)])
 assert abs(x@mu-liquid(x,t))<1e-7
 def minimum(n):
  out=[]
  for name,z,g in solids(t,n):
   d=g-z@mu;i=d.argmin()
   out.append((d[i],name,*z[i]))
  return min(out)
 d,name,*z=minimum(4000);err=minimum(1000)[0]-d
 assert err>=-1e-7
 # explicit finite perturbation, conserving composition
 a=min(1e-6,min(x)/2);rem=x-a*np.array(z)
 gain=liquid(rem,t)+a*(d+z@mu)-liquid(x,t)
 if d< -1:assert gain<0
 return [d,name,*z,err,gain/a]
def main():
 root=here.parent/'AlCuZr_temperature'/'results'
 w=pd.read_csv(root/'AC_steps_97.csv');old=pd.read_csv(root/'AC_archive_52.csv')
 rows=[]
 def one(code,group,x,t):
  rows.append([code,group,t,*x,*test(x,t)])
 for r in w.itertuples():
  if r.flag=='binary':continue
  x=np.array([r.x_Al,r.x_Cu,r.x_Zr])
  h=excess(x,1485)-1485*excess(x,1485+1e-16j).imag/1e-16
  assert abs(h/1000-r.C3_1485)<1e-6
  one(r.code,r.flag,x,1485)
  if r.flag=='pending_phase':
   one(r.code,'cell800',np.array([r.N_Al,r.N_Cu,r.N_Zr])/800,1485)
   one(r.code,'sensitivity',x,1450)
   for temp in (1470,1490):one(r.code,'check'+str(temp),x,temp)
 for r in old.itertuples():
  f=dict(re.findall(r'([A-Z][a-z]?)([0-9.]+)',r.composition))
  x=np.array([float(f[k]) for k in elements]);x/=x.sum()
  for t in (1450,1485):one(str(r.idx),'archive' if t==1450 else 'counterfactual',x,t)
 df=pd.DataFrame(rows,columns='id group T_K Al Cu Zr TPD_Jmol test_phase Al_s Cu_s Zr_s grid_delta_Jmol finite_slope_Jmol'.split())
 df['status']=np.where(df.TPD_Jmol< -1,'excluded_L_only','unresolved')
 df['auto_submit']='no'
 df.to_csv(here/'TPD.csv',index=False,float_format='%.11g')
 print(df.groupby(['group','status']).size(),df.grid_delta_Jmol.max())
 print(df.query('group=="pending_phase"').groupby(['test_phase','status']).TPD_Jmol.agg(['size','min','max']))
 print(df.pivot(index='id',columns='group',values='status')[['pending_phase','cell800','sensitivity']].value_counts())
if __name__=='__main__':main()
