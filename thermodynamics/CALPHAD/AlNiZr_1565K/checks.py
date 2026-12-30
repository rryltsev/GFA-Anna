from points import *
import symengine as se
def check_binary(db):
 rows=[]
 f0=np.linspace(.01,.99,99)
 for f in models['A']:
  b=Database(str(root/'tdb'/(f+'.tdb')))
  comps=sorted(b.elements);ph=filter_phases(b,comps);u=sorted(set(comps)-{'VA'})
  cond={v.X(u[0]):f0,v.T:1565,v.P:101325,v.N:1}
  def sides(data):
   eq=equilibrium(data,comps,filter_phases(data,comps),cond,calc_opts={'pdens':1200})
   g=eq.GM.values.squeeze()
   fl=np.sum(np.where(eq.Phase.values.squeeze()=='LIQUID',eq.NP.values.squeeze(),0.),axis=-1)
   return g,fl
  g,h=sides(b);G,H=sides(db)
  rows.extend(dict(file=f,elem=u[0],x=xx,GM_binary=y,GM_merged=z,L_binary=t,L_merged=s)for xx,y,z,t,s in zip(f0,g,G,h,H))
  print(f,'nonnan',np.isfinite(g+G).sum(),'maxDG',np.abs(g-G).max(),'maxLF',abs(h-H).max(),flush=True)
 save('check_binary.csv',rows)
def check_external(db):
 # Chen et al., J. Phase Equilib. Diffus. 34 (2013) 390–402, Table 3, alloys 1–10. Only phase state, not identification, is tested.
 w=makews(db,1200,T=1323.15)
 out=[]
 for i,(n,z) in enumerate([(83.6,5),(61.6,7),(73,20),(70.7,25),(80,10),(65,2),(55,20),(55,27),(53,40),(44,35)],1):
  x=np.array([100-n-z,n,z])/100
  y=single(w,x)
  out.append(dict(Chen_Table3=i,xAl=x[0],xNi=x[1],xZr=x[2],T_K=1323.15,reported='solids only',**y))
  print('Chen',i,y['phases'],y['liquid'])
 save('Chen_1323K.csv',out)
def tangent(db):
 # dG of the imposed homogeneous liquid relative to the solid with minimum distance from its tangent plane.
 r0=readinputs();xs=np.array([vec(r)for r in r0]);T=1565.
 ps=filter_phases(db,elements);ps.remove('LIQUID')
 m=Model(db,elements,'LIQUID')
 s=sorted(m.site_fractions,key=str)
 g=m.GM
 fu=se.Lambdify([v.T,*s],[g,*[g.diff(k)for k in s]],backend='lambda')
 tmp=fu(np.column_stack([T*np.ones(len(xs)),xs]));G=tmp[:,0]; grad=tmp[:,1:]
 mu=grad+(G-np.sum(xs*grad,axis=1))[:,None]
 def at(nd):
  data=calculate(db,elements,ps,P=101325,N=1,T=T,pdens=nd,output='GM')
  p=data.Phase.values.squeeze();Y=data.X.values.squeeze();gS=data.GM.values.squeeze()
  assert list(data.component.values)==['AL','NI','ZR']
  gap=np.empty(len(xs));cryst=[]
  for j in range(0,len(xs),8):
   z=gS[:,None]-Y@mu[j:j+8].T
   u=np.argmin(z,axis=0)
   gap[j:j+8]=np.amin(z,axis=0);cryst.extend(p[u])
  return gap,cryst
 gap1,p1=at(1000);gap,p=at(5000)
 with (root/'results'/'eq_A.csv').open(encoding='utf-8-sig')as f:
  base={t['code']:t for t in csv.DictReader(f)if t['mode']=='nom' and t['T']=='1565'}
 out=[]
 for i,r in enumerate(r0):
  q=base[r['code']]
  out.append(dict(code=r['code'],G_liquid=G[i],G_eq=q['GM'],Gliq_minus_eq=G[i]-float(q['GM']),min_TPD_solid=gap[i],closest_solid=p[i],TPD_check=gap1[i],agreement=int((gap[i]>0)==(q['phases']=='LIQUID'))))
 save('TPD.csv',out)
 print('TPD',sum(t['agreement']for t in out),'of',len(out), 'max sampling change',abs(gap-gap1).max(),'min absolute',abs(gap).min())
def gridcheck():
 g=np.load(root/'results/grid240.npz');ph=g['phase'];fr=np.nan_to_num(g['amount']);x=np.nan_to_num(g['xphase']);A=g['AL'];N=g['NI'];C=np.c_[A,N,1-A-N]
 err=np.max(np.abs(C-(fr[:,:,None]*x).sum(axis=1)),axis=1)
 print('grid',err.max(),np.sum(err>1e-7),np.isnan(g['GM']).sum(),len(A),'sumErr',abs(fr.sum(1)-1).max())
 co=collections.Counter('+'.join(sorted(p for p,f in zip(t,u)if f>1e-7))for t,u in zip(ph,fr))
 save('assemblages.csv',[{'phases':str(k),'nodes':v}for k,v in co.most_common()])
 print('smallest',co.most_common()[-4:])
if __name__=='__main__':
 db=build()
 gridcheck()
 tangent(db)
 check_external(db)
 check_binary(db)
