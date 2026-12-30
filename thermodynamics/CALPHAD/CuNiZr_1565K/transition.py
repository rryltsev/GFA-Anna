"""Direct equilibrium scans and bisection for each liquidus and both composition cuts."""
from points import *
def liquidus():
 w=makews(build(),1300);g=[]
 for i,r in enumerate(rows):
  x=vec(r)
  def at(t):return point(w,x,t)['phases']
  def isliq(p):return all(l=='LIQUID'for l in p.split('+'))
  ts=[1073.15,1173.15,1293.15,1350,1400,1450,1500,1550,1560,1565,1566,1568,1570,1600,1650,1700,1750,1800,1850,1900,2000,2100]
  phases=[at(t)for t in ts]
  idx=[i for i,p in enumerate(phases)if not isliq(p)]
  assert idx and max(idx)<len(ts)-1,(r['code'],phases)
  j=max(idx)
  low,high=ts[j],ts[j+1];prev=phases[j];above=phases[j+1]
  while high-low>.16:
   t=(low+high)/2;z=at(t)
   if isliq(z):high=t;above=z
   else:low=t;prev=z
  g.append(dict(code=r['code'],T_K=r['T_K'],lo_K=low,hi_K=high,Tliq_K=(low+high)/2,below=prev,above=above,reentrant=int(len(idx)!=j+1),**{f'T{t:g}':p for t,p in zip(ts,phases)}))
  if i%20==0:print(i,r['code'],low,high,flush=True)
 save('liquidus.csv',g)
def cuts():
 g=[];ed=[]
 for m,T,q in [('A',1565,.64),('A',1565,.36),('A',1568,.64),('A',1566,.36),('P',1565,.64),('P',1565,.36)]:
  w=makews(build(m),1600,T)
  def at(x):return single(w,np.array([x,q*(1-x),(1-q)*(1-x)]))
  X=np.linspace(1.e-7,1-1.e-7,501 if m=='A' and T==1565 else 201)
  for i,a in enumerate(X):
   state=at(a);ph=state['phases']
   if i and ph!=prev:
    lo,hi=X[i-1],a
    for it in range(14):
     z=(hi+lo)/2
     if at(z)['phases']==prev:lo=z
     else:hi=z
    ed.append(dict(model=m,T=T,q=q,xCu=(lo+hi)/2,left=prev,right=ph))
   prev=ph
   g.append(dict(model=m,T=T,q=q,xCu=a,**state))
  print(m,T,q,[(round(r['xCu'],5),r['right'])for r in ed if (r['model'],r['T'],r['q'])==(m,T,q)],flush=True)
 save('cuts.csv',g);save('edges.csv',ed)
if __name__=='__main__':cuts();liquidus()
