"""Thermodynamics of forced homogeneous liquid at each composition, plus equilibrium if solids are suppressed."""
from points import *
import symengine as se
from functools import lru_cache
@lru_cache(None)
def fn(m):
 db=build(m)
 a=Model(db,elements,'LIQUID')
 y=sorted(a.site_fractions,key=str)
 assert [str(k.species)for k in y]==['CU','NI','ZR']
 g=a.GM;grad=[g.diff(k)for k in y];hess=[j.diff(k) for j in grad for k in y]
 return se.Lambdify([v.T,*y],[g,a.HM,*grad,*hess],backend='lambda')
def calc(m,x,t):
 x=np.asarray(x)
 a=np.vstack([x,np.eye(3)])
 def gx(T):
  z=fn(m)(np.c_[np.full(len(a),T),a])
  return z,z[:-3,:2]-x@z[-3:,:2]
 z,mix=gx(t);d=.02;h2=mix[:,0]-t*(gx(t+d)[1][:,0]-gx(t-d)[1][:,0])/(2*d)
 assert np.max(abs(mix[:,1]-h2))<.01
 G=z[:-3,0];grad=z[:-3,2:5];mu=grad+(G-np.sum(x*grad,axis=1))[:,None]
 b=np.array([[1.,0.,-1.],[0.,1.,-1.]])
 h=z[:-3,5:].reshape((-1,3,3));ht=b@h@b.T
 mineig=np.linalg.eigvalsh(ht)[:,0]
 u,w,r=x.T
 rk=(((-12048.61 if m=='P' else 12048.61)-1861.61*(u-w))*u*w+(-67897.6-5634.86*(u-r))*u*r+
     (-232280.21+.01384*t**2+(-88738.49+.003548*t**2)*(w-r)+23758*(w-r)**2)*w*r)
 if m not in ('B','X'):rk+=u*w*r*(-88930*u+73360*w-85000*r)
 assert max(abs(rk-mix[:,1]))<.001
 return dict(G=G,Hmix=mix[:,1]/1000,RK=rk/1000,mu=mu,eig=mineig)
def tangent(db,x,mu,t,nd):
 ps=[p for p in db.phases if p!='LIQUID']
 data=calculate(db,elements,ps,P=101325,N=1,T=t,pdens=nd,output='GM')
 p=data.Phase.values.squeeze();y=data.X.values.squeeze();gs=data.GM.values.squeeze()
 assert list(data.component.values)==['CU','NI','ZR']
 gap=[];cryst=[]
 for j in range(0,len(x),15):
  z=gs[:,None]-y@mu[j:j+15].T
  u=np.argmin(z,axis=0);gap.extend(np.amin(z,axis=0));cryst.extend(p[u])
 return np.array(gap),cryst
def main():
 db=build()
 w=Workspace(database=db,components=elements,phases=['LIQUID'],conditions={v.T:1565,v.P:101325,v.N:1,v.X('CU'):.20,v.X('NI'):.42},calc_opts={'pdens':2400})
 eqa={(r['code'],r['temp']):r for r in read('results/eq_A.csv')if r['mode']=='nom'}
 data=[]
 for T in [1565,1566,1568]:
  rs=[r for r in rows if T==1565 or int(r['T_K'])==T]
  x=np.array([vec(r) for r in rs])
  z={m:calc(m,x,T) for m in 'APB'}
  k=z['A'];gap,ph=tangent(db,x,k['mu'],T,6000);gap2,_=tangent(db,x,k['mu'],T,1200)
  for j,r in enumerate(rs):
   e=eqa[r['code'],'1565' if T==1565 else 'run']
   ss=point(w,x[j],T)
   dg=k['G'][j]-float(e['GM']);dl=k['G'][j]-ss['GM']
   data.append(dict(code=r['code'],T_K=T,Hexp=float(r['Hexp']),H_A=z['A']['Hmix'][j],H_P=z['P']['Hmix'][j],H_binary=z['B']['Hmix'][j],H_ternary=z['A']['Hmix'][j]-z['B']['Hmix'][j],H_RK_A=k['RK'][j],G_liq=k['G'][j],G_eq=float(e['GM']),gap_G=dg,Hess_min=k['eig'][j],TPD_solid=gap[j],TPD_low=gap2[j],closest=ph[j],liquid_only=ss['phases'],gap_G_L=dl,agreement=int((e['phases']=='LIQUID')==(gap[j]>0 and dl<.001)),**{'meta_'+l:v0 for l,v0 in ss.items() if l.startswith(('p1_','p2_','amount'))}))
   assert dg>-.002 and dl>-.002
  print(T,Counter((q['liquid_only'],q['Hess_min']<0,q['agreement']) for q in data if q['T_K']==T),np.max(abs(gap-gap2)),min(abs(gap)),flush=True)
 save('thermo.csv',data)
if __name__=='__main__':main()
