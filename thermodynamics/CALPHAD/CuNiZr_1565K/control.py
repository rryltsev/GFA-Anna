from points import *
def test():
 result=[];binary=[];ws=[]
 for m in 'APR':
  db=build(m)
  w=makews(db,2600,1073.15)
  for z in read('input/Hermana800.csv'):
   n,b=float(z['Ni_atpct'])/100,float(z['Zr_atpct'])/100
   x=np.array([1-n-b,n,b])
   a=point(w,x,1073.15)
   result.append(dict(model=m,**z,nominal_Cu=round(x[0]*100,5),match=int(set(a['phases'].split('+'))==set(z['reported'].split('+'))),**a))
  print(m,'800C',sum(r['match'] for r in result if r['model']==m),[r['alloy']for r in result if r['model']==m and r['liquid']>1.e-6])
  for T in [1073.15,1293.15,1565]:
   for n in [.1,.3,.5,.7,.9]:
    a=point(w,np.array([1-n-1e-8,n,1e-8]),T)
    binary.append(dict(model=m,xNi=n,xZr=1e-8,T_K=T,**a))
    if n==.5:print(m,T,a['phases'],a['liquid'])
  if m=='A':
   for z in [.0842,.0827,.0869,.0912,.0974,.1035,.1096,.1154,.1195,.1238,.1272,.1302,.1336,.1370,.1408,.8102,.7970,.7639,.7507,.7392,.7087,.6788,.6686,.6579,.6296,.6038,.5947,.5863,.5639,.5424,.536,.53,.51,.4908,.4854,.4811,.461,.4393,.4329,.4276,.4111,.3964,.3933,.3898,.3747,.3714]:
    ws.append(dict(xZr=z,star=int(z in [.137,.1408]),**point(w,np.array([1e-8,1-z-1e-8,z]),1565)))
   print('WS III',[(r['xZr'],r['star'],r['phases'],round(r['liquid'],3))for r in ws if r['star'] or r['phases']!='LIQUID'])
 save('CuNi_side.csv',binary);save('Hermana_T1.csv',result);save('WS_NiZr.csv',ws)
def limiting():
 a=build('A');b=build('B');comp=[]
 for name in files:
  d=Database(str(tdb/(name+'.tdb')))
  elems=sorted(d.elements);u=sorted(set(elems)-{'VA'})[0]
  f=np.linspace(.01,.99,99)
  def side(db,T):
   cond={v.X(u):f,v.T:T,v.P:101325,v.N:1}
   eq=equilibrium(db,elems,filter_phases(db,elems),cond,calc_opts={'pdens':1200})
   return eq.GM.values.squeeze(),np.sum(np.where(eq.Phase.values.squeeze()=='LIQUID',eq.NP.values.squeeze(),0.),axis=-1)
  for T in [1073.15,1293.15,1565]:
   g,l=side(d,T);ga,la=side(a,T);gb,lb=side(b,T)
   assert np.all(np.isfinite(g+ga+gb))
   comp.extend(dict(file=name,T_K=T,el=u,x=ff,dG_A=gg,dL_A=ll,dG_B=gg2,dL_B=ll2)for ff,gg,ll,gg2,ll2 in zip(f,ga-g,la-l,gb-g,lb-l))
   print(name,T,'abs max dGM and dL',abs(ga-g).max(),abs(la-l).max(),abs(gb-g).max(),abs(lb-l).max(),flush=True)
 save('binary_check.csv',comp)
if __name__=='__main__':test();limiting()
