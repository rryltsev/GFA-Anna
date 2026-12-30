from points import *
def scan(name):
 db=build(name); w=makews(db,1200)
 out=[]; edges=[]
 for q in [.64,.36]:
  def probe(x):
   return single(w,[x,(1-x)*q,(1-x)*(1-q)])
  xx=np.linspace(1e-7,1-1e-7,501 if name=='A' else 201)
  prev=None
  for i,x in enumerate(xx):
   p=probe(x);cur=p['phases']
   if i and cur!=prev:
    lo=xx[i-1];hi=x
    for k in range(14):
     mid=(lo+hi)/2
     if probe(mid)['phases']==prev:lo=mid
     else:hi=mid
    edges.append(dict(model=name,q=q,xAl=(lo+hi)/2,left=prev,right=cur))
   prev=cur
   out.append(dict(model=name,q=q,xAl=x,**p))
 print(edges,flush=True)
 save(f'cut_{name}.csv',out);save(f'edge_{name}.csv',edges)
if __name__=='__main__':scan(sys.argv[1])
