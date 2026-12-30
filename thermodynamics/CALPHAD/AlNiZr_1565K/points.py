"""Точечные равновесия, фазы и мольные доли. Доли фаз отнесены к количеству атомов."""
from database import *
import sys,csv,collections,time
def readinputs():
 data=list(csv.DictReader(open(root/'input/AN_137.csv',encoding='utf-8-sig')))
 return [r for r in data if r['included']=='1' or r['marked_a']=='1']
def vec(r,mode='nom'):
 labels={'nom':['xAl','xNi','xZr'],'bath':['bath_'+k for k in ['Al','Ni','Zr']],'cell':['N_'+k for k in ['Al','Ni','Zr']],'end':['end_'+k for k in ['Al','Ni','Zr']]}
 x=np.array([float(r[k]) for k in labels[mode]])
 return x/x.sum()
def save(name,rows):
 with (root/'results'/name).open('w',encoding='utf-8-sig',newline='')as fp:
  w=csv.DictWriter(fp,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def makews(db,nd=1200,T=1565):
 ps=filter_phases(db,elements)
 return Workspace(database=db,components=elements,phases=ps,conditions={v.T:T,v.P:101325,v.N:1,v.X('AL'):.20,v.X('NI'):.42},calc_opts={'pdens':nd})
def single(w,x):
 w.conditions[v.X('AL')]=float(x[0]);w.conditions[v.X('NI')]=float(x[1])
 eq=w.eq
 gm=float(eq.GM.item())
 if not np.isfinite(gm):raise ValueError(('no convergence',x))
 phases=sorted([(str(p),float(f),y) for p,f,y in zip(eq.Phase.ravel(),eq.NP.ravel(),eq.X.reshape(-1,3)) if p and np.isfinite(f) and f>1e-9],key=lambda z:(z[0]!='LIQUID',z[0]))
 fl=sum(f for p,f,y in phases if p=='LIQUID')
 resid=np.max(np.abs(sum(f*y for p,f,y in phases)-x))
 if resid>1e-6:raise ValueError(('atom balance',resid,x))
 out=dict(phases='+'.join(p for p,f,y in phases),liquid=fl,f_solid=1-fl,GM=gm,atom_err=resid,mu_Al=eq.MU.ravel()[0],mu_Ni=eq.MU.ravel()[1],mu_Zr=eq.MU.ravel()[2])
 for i,(p,f,y)in enumerate(phases,1):
  out.update({f'phase{i}':p,f'amount{i}':f,**{f'p{i}_x'+k:t for k,t in zip(['Al','Ni','Zr'],y)}})
 return out
def solve(name,nd=1200):
 t=time.time()
 db=build(name)
 w=makews(db,nd)
 rows=readinputs()
 out=[]
 cases=[('nom',1565),('bath',1565),('cell',1565),('nom',1560),('nom',1570),('end',1565)] if name=='A' else [('nom',1565),('bath',1565)]
 if name=='X':cases=[('nom',1565)]
 for mode,T in cases:
  w.conditions[v.T]=T;co=collections.Counter()
  for r in rows:
   if mode=='cell' and not r['N_Al']:continue
   x=vec(r,mode)
   y=single(w,x)
   out.append(dict(model=name,T=T,mode=mode,code=r['code'],marked_a=r['marked_a'],old=r['old'],xAl=x[0],xNi=x[1],xZr=x[2],**y))
   co[(r['marked_a'],y['phases'])]+=1
  print(name,mode,T,co,round(time.time()-t,2),flush=True)
 save('eq_'+name+'.csv',out)
if __name__=='__main__':solve(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 1200)
