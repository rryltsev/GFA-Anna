"""Independent PHSS*Gamma implementation. Fractions sum to one; radii in nm;
H in kJ/mol. Binary constants from Shindo et al. Mater Trans 43 (2002),
2502-2508, Table 1. No fit to Maiorova's candidate compositions or PHSS.
Element order: Zr, Ni, Al. D[i,j] = interfacial enthalpy of i in j.
"""
import numpy as np
from scipy.optimize import root
R=np.array([.1603,.1246,.1432])
D=np.array([[0,-237,-240],[-165,0,-118],[-208,-139,0]],float)
FAMILIES=[(1,2,0),(1,0,2),(0,2,1)]

def entropy(c,r=R,xi=.64):
 c=np.asarray(c);s2=np.sum(c*r**2,axis=-1);s3=np.sum(c*r**3,axis=-1)
 y1=0.;y2=0.
 for i in range(len(r)):
  for j in range(i+1,len(r)):
   v=c[...,i]*c[...,j]*(r[i]-r[j])**2
   y1=y1+(r[i]+r[j])*v/s3
   y2=y2+r[i]*r[j]*v*s2/s3**2
 y3=s2**3/s3**2;z=1/(1-xi)
 ss=1.5*(z*z-1)*y1+1.5*(z-1)**2*y2-(.5*(z-1)*(z-3)+np.log(z))*(1-y3)
 # End points handled by the continuous convention 0 log 0 = 0.
 with np.errstate(divide='ignore',invalid='ignore'):
  sc=-np.sum(np.where(c==0,0,c*np.log(c)),axis=-1)
 return ss,sc

def binary(t,i,j,d=D):
 return t*(1-t)*((1-t)*d[i,j]+t*d[j,i])

def enthalpy(c,method='gallego',d=D,asym=0):
 c=np.asarray(c);out=0.
 if method=='toop':
  a=asym;b,k=[i for i in range(3) if i!=a];s=c[...,b]+c[...,k]
  return c[...,b]/s*binary(c[...,a],a,b,d)+c[...,k]/s*binary(c[...,a],a,k,d)+s*s*binary(c[...,b]/s,b,k,d)
 for i in range(c.shape[-1]):
  for j in range(i+1,c.shape[-1]):
   ci,cj=c[...,i],c[...,j]
   term=ci*cj*(cj*d[i,j]+ci*d[j,i])
   if method=='kohler':
    den=ci+cj
    with np.errstate(divide='ignore',invalid='ignore'):term=np.where(den==0,0,term/den)
   out=out+term
 return out

def phss(c,method='gallego',r=R,d=D,xi=.64,asym=0):
 ss,sc=entropy(c,r,xi);return enthalpy(c,method,d,asym)*ss*sc

def compose(v,family):
 i,j,k=FAMILIES[family];c=np.zeros(3,dtype=np.result_type(v,float));c[i],c[j]=v;c[k]=1-v[0]-v[1];return c

def gamma(c,family=0,r=R):
 i,j,k=FAMILIES[family];a=c[...,i]*r[i]-c[...,k]*r[k];b=c[...,j]*r[j]-c[...,k]*r[k]
 return a/b

def theta(v,family=0,**kw):
 c=compose(v,family);g=gamma(c,family,kw.get('r',R));p=phss(c,**kw);return np.array([p*g,p/g])

def station(v,family=0,**kw):
 # Relative derivative equations equivalent to theta1_x=theta2_y=0,
 # where both functions are finite and nonzero.
 with np.errstate(all='ignore'):
  vals=theta(v,family,**kw)
  out=[]
  for j in range(2):
   q=np.array(v,dtype=complex);q[j]+=1e-24j
   out.append(np.imag(theta(q,family,**kw)[j])/1e-24/vals[j])
 return np.array(out)

def details(v,family=0,**kw):
 c=compose(v,family);vals=theta(v,family,**kw);h=2e-5;curv=[]
 for j in range(2):
  shift=np.eye(2)[j]*h
  curv.append((theta(v+shift,family,**kw)[j]-2*vals[j]+theta(v-shift,family,**kw)[j])/h**2)
 return {'c':c.tolist(),'p':float(phss(c,**kw)),'g':float(gamma(c,family,kw.get('r',R))), 'curvatures':curv,'is_two_minima':bool(min(curv)>0),'residual':float(np.linalg.norm(station(v,family,**kw)))}

def roots(family=0,**kw):
 found=[]
 for x in np.linspace(.06,.88,10):
  for y in np.linspace(.06,.88,10):
   if x+y>=.96:continue
   sol=root(lambda v:station(v,family,**kw),[x,y],tol=1e-10)
   v=sol.x;c=compose(v,family)
   if not sol.success or min(c)<.001 or np.linalg.norm(station(v,family,**kw))>1e-6:continue
   if all(np.linalg.norm(v-q)>1e-5 for q in found):found.append(v)
 return [details(v,family,**kw) for v in found]
