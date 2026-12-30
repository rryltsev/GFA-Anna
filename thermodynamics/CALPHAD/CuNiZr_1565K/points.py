from database import *
from collections import Counter
rows=read('input/CN_119.csv')
assert len(rows)==119
def vec(r,mo='nom'):
 x=np.array([float(r[dict(nom='x',bath='bath_',cell='N_',end='end_',archive='archive_')[mo]+k])for k in ['Cu','Ni','Zr']])
 return x/x.sum()
def makews(db,nd=1200,T=1565):
 ps=filter_phases(db,elements)
 return Workspace(database=db,components=elements,phases=ps,conditions={v.T:T,v.P:101325,v.N:1,v.X('CU'):.20,v.X('NI'):.42},calc_opts={'pdens':nd})
def single(w,x):
 w.conditions[v.X('CU')]=float(x[0]);w.conditions[v.X('NI')]=float(x[1])
 eq=w.eq
 gm=float(eq.GM.item())
 if not np.isfinite(gm):raise ValueError(('no convergence',x))
 phases=sorted([(str(p),float(f),y) for p,f,y in zip(eq.Phase.ravel(),eq.NP.ravel(),eq.X.reshape(-1,3)) if p and np.isfinite(f) and f>1e-9],key=lambda z:(z[0]!='LIQUID',z[0]))
 fl=sum(f for p,f,y in phases if p=='LIQUID')
 resid=np.max(np.abs(sum(f*y for p,f,y in phases)-x))
 if resid>1e-6:raise ValueError(('atom balance',resid,x))
 out=dict(phases='+'.join(p for p,f,y in phases),liquid=fl,f_solid=1-fl,GM=gm,atom_err=resid,mu_Cu=eq.MU.ravel()[0],mu_Ni=eq.MU.ravel()[1],mu_Zr=eq.MU.ravel()[2])
 for i,(p,f,y)in enumerate(phases,1):
  out.update({f'phase{i}':p,f'amount{i}':f,**{f'p{i}_x'+k:t for k,t in zip(['Cu','Ni','Zr'],y)}})
 return out
def point(w,x,T):
 w.conditions[v.T]=T
 try:return single(w,x)
 except ValueError:return single(makews(w.database,2400,T),x)
def solve(m,pdens=1600):
 w=makews(build(m),pdens)
 res=[]
 cs=[('nom','run'),('nom',1565),('nom',1560),('nom',1570),('bath','run'),('cell','run'),('archive',1568),('end','run'),('nom',1566),('nom',1568)] if m=='A'else [('nom','run'),('nom',1565)]
 for mo,temp in cs:
  count=Counter()
  for r in rows:
   T=int(r['T_K'])if temp=='run'else temp
   x=vec(r,mo);z=point(w,x,T)
   count[z['phases']]+=1
   res.append(dict(model=m,mode=mo,temp=temp,T_K=T,code=r['code'],xCu=x[0],xNi=x[1],xZr=x[2],**z))
  print(m,mo,temp,count,flush=True)
 save('eq_'+m+'.csv',res)
if __name__=='__main__': 
 for m in sys.argv[1:]:solve(m)
