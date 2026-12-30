"""Zhou, Schmid, Sommer 1999. Table 3. Independent reconstruction for liquid Al-Cu-Zr only.
Basis 1 mole of atoms. Species order Al, Cu, Zr, AlCu3, Al2Zr, Cu2Zr, AlCuZr.
Use H,S as printed (separately) and test temperature coefficient rounding."""
import numpy as np
from scipy.optimize import least_squares
R=0.008314462618
def pars(T,tern):
 N=3+int(tern)
 A=np.array([[1,2,0,1],[3,0,2,1],[0,1,1,1]],float)[:,:N]
 L=np.zeros((3+N,3+N))
 for i,j,l,m,n in [(0,1,-38.57,-74.78,-11.37),(0,2,-75.85,-28.87,-125.06),(1,2,-55.33,-25.88,-48.77)]:
  k={(0,1):3,(0,2):4,(1,2):5}[i,j]
  L[i,j]=l;L[i,k]=m;L[j,k]=n
 if tern:L[:3,-1]=[-65.8,-80.04,-58.6]
 t=min(T,1650.);t0=1650.
 h=np.array([-82.95,-155.14,-55.94,-160.4-.091*(t-t0)+.00107*(t**2-t0**2)-3.7e-7*(t**3-t0**3)])[:N]
 s=np.array([-.0348,-.045,-.02214,-.024-.091*np.log(t/t0)+.00214*(t-t0)-5.5e-7*(t**2-t0**2)])[:N]
 return A,L+L.T,h,s
def solve(x,T,tern,multi=True):
 x=np.array(x);A,L,h,s=pars(T,tern); N=len(h);assert min(x)>0 and abs(sum(x)-1)<1e-7
 def res(v,full=False):
  n=np.exp(v)
  z=n/n.sum()
  b=L@z
  mu=R*T*np.log(z)+b-.5*(z@b)
  r=np.r_[np.log((n[:3]+A@n[3:])/x),(h-T*s+mu[3:]-A.T@mu[:3])/(R*T)]
  if full:
   H=h@n[3:]+.5*(n@b);S=s@n[3:]-R*(n@np.log(z));return H-T*S,H,n,np.max(np.abs(r))
  return r
 sol=[]
 lim=np.min(x[:,None]/np.maximum(A,1e-12),axis=0)
 for i in (range(N+2) if multi else range(1)):
  F=np.ones(N)*.04
  if i==0:F[:]=.12
  if i>=2:F[i-2]=.90
  c=lim*F
  v=np.log(np.r_[np.maximum(x-A@c,1.e-8),c])
  o=least_squares(res,v,bounds=(-100,.001),ftol=2e-12,xtol=2e-12,gtol=2e-12,max_nfev=250)
  g,H,n,err=res(o.x,True)
  if err<1.e-7:sol.append((float(g),float(H),n,err))
 if not sol:
  if multi:raise RuntimeError(x)
  return solve(x,T,tern,True)
 best=min(sol,key=lambda i:i[0])
 return (best[1],best[0],best[3],len(sol),max(t[1] for t in sol)-min(t[1] for t in sol))
if __name__=='__main__':
 for x in [[1/3]*3,[.55*.64,.45*.64,.36],[.4,.46*.6,.54*.6],[.075,.275,.65]]:
  for T in (1485,1568):
   print(x,T, [np.round(solve(x,T,k),5).tolist() for k in [False,True]])
