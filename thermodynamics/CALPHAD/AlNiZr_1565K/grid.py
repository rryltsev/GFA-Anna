"""Сетка с треугольными ячейками для изотермического сечения. Все составы — атомные доли."""
from database import *
import time,sys
def grid(k,nd=700,model='A',T=1565):
 db=build(model);ps=filter_phases(db,elements)
 t=time.time()
 # Узлы границы смещены внутрь на 10^-8 во избежание исчезающих компонентов.
 eps=1.e-8
 xs=np.arange(k+1)/k*(1-3*eps)+eps
 out=equilibrium(db,elements,ps,{v.T:T,v.P:101325,v.N:1.0,v.X('AL'):xs,v.X('NI'):xs},calc_opts={'pdens':nd})
 print(k,nd,time.time()-t,out.GM.dims,flush=True)
 dims=np.argwhere(np.add.outer(np.arange(k+1),np.arange(k+1))<=k)
 a,n=dims.T
 def take(key):return out[key].values[0,0,0,a,n]
 assert out.GM.dims==('N','P','T','X_AL','X_NI')
 import collections
 print(collections.Counter(take('Phase').ravel()),'missing',np.isnan(take('GM')).sum(),flush=True)
 np.savez_compressed(root/'results'/f'grid{k}.npz',AL=xs[a],NI=xs[n],phase=take('Phase'),amount=take('NP'),xphase=take('X'),mu=take('MU'),GM=take('GM'))
if __name__=='__main__':grid(int(sys.argv[1]),int(sys.argv[2]))
