# Numeric parameters in J/mol of atoms. Values in each list are in increasing RK order.
import numpy as np,itertools
al={'Al-Cu':[(-67094,8.555),(32148,-7.118),(5915,-5.889),(-7290,5.5)],'Al-Zr':[(-184478,50.033),(-20276.5,7.3515),(48183.91,-10.623)],'Cu-Zr':[(-140638.6,444.1606,-51.3121),(-22066.2,84.9923,-9.6125),(56633.154,-307.3817,36.8512),(-22368.7,119.5438,-13.6488)]}
cu={'Cu-Ni':[(-12048.61,1.29093),(-1861.61,.94201)],'Ni-Zr':[(-232280.21,74.1438,0,-.01384),(-88738.49,47.3991,0,-.003548),(23758,-14.9104)],'Cu-Zr':[(-67897.6,18.0843),(-5634.86,3.3207)]}
ni={'Ni-Zn':[(-50721.64,7.34178),(8436.3+1.97211,0),(-25136.08,11.79072)],'Ni-Sn':[(-105002.87,197.8089,-29.6959),(-28342.17,52.5528,-7.56094),(5582.31,0)],'Sn-Zn':[(19314.64,-75.89949,8.751396),(-5696.28,4.20198),(1037.22,.98362)]}
ag={'Ag-Cu':[(15123.22,0),(-426.26,0)],'Cu-Ga':[(-49437.4,102.82605,-11.846535),(-94083.045,374.46608,-44.081496),(-83026.154,437.39141,-52.983933)],'Ag-Ga':[(-19643.7987,63.658965,-8.62025618),(-38747.7601,140.716275,-16.1115178),(-25745.6828,140.455355,-17.4166652)]}
models={
'Al-Cu-Zr':('04',al,{'Al':(-417439.6,100.2335),'Cu':(150013.2,0),'Zr':(0,0)},'Al'),
'Cu-Ni-Zr':('06',cu,{'Cu':(-88930,0),'Ni':(73360,0),'Zr':(-85000,0)},'Zr'),
'Ni-Sn-Zn':('39',ni,{'Ni':(-61884.2,6.5534),'Sn':(45415.515,-18.16),'Zn':(-17196.2+17.82,0)},'Ni'),
'Ag-Cu-Ga':('37+36',ag,{'Ag':(-100506.871,63.7876788),'Cu':(-97638.1356,6.43536276e7),'Ga':(-11442.1032,-38.986162)},'Ga')}
cobalt={'Co-Zr':[(-145951,20),(-12061.8,-5.337),(5415.8,0)]}
def Hcoeff(r,T):
 a,b,c,d,e=(*r,0,0,0,0,0)[:5];return (a-c*T-d*T**2+2*e/T)/1000
def reduceT(bs,T):return {k:np.array([Hcoeff(r,T) for r in rs]) for k,rs in bs.items()}
def calc2(x,ls,asym=None):
 result=0.
 for i,j in itertools.combinations(x,2):
  if x[i]*x[j]==0:continue
  if i>j:i,j=j,i
  if asym is None: z=x[i]-x[j]
  elif i==asym:z=2*x[i]-1
  elif j==asym:z=1-2*x[j]
  else:z=(x[i]-x[j])/(x[i]+x[j])
  result+=x[i]*x[j]*sum(a*z**k for k,a in enumerate(ls[i+'-'+j]))
 return result
def term(x,tr):return np.prod(list(x.values()))*sum(x[i]*r[0] for i,r in tr.items())/1000
def gex(x,T,bs,tr):
 # long double, important for large b in 37. Independent evaluation of G.
 def L(r):
  a,b,c,d,e=(*r,0,0,0,0,0)[:5];return a+b*T+c*T*np.log(T)+d*T*T+e/T
 z=np.prod(list(x.values()))*sum(x[i]*L(r) for i,r in tr.items())
 for k,v in bs.items():
  i,j=k.split('-')
  for n,r in enumerate(v):z+=x[i]*x[j]*(x[i]-x[j])**n*L(r)
 return z/1000
def fd(x,T,bs,tr,step=.1):
 T=np.longdouble(T);step=np.longdouble(step)
 return float(gex(x,T,bs,tr)-T*(gex(x,T+step,bs,tr)-gex(x,T-step,bs,tr))/(2*step))
def vals(x,T,model):
 nr,bs,tr,asym=models[model];ls=reduceT(bs,T);H2=calc2(x,ls);H3=H2+term(x,tr)
 return {'article':nr,'C2star':H2,'C3':H3,'d3':H3-H2,'C2Toop':calc2(x,ls,asym),'asym':asym}
