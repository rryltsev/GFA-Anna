"""Calculate equilibrium on a regular simplex grid."""
from database import *
import collections
def grid(m,k,T,pdens=1200):
 db=build(m);ps=filter_phases(db,elements)
 t=time.time()
 eps=1.e-8
 xs=np.arange(k+1)/k*(1-3*eps)+eps
 w=equilibrium(db,elements,ps,{v.T:T,v.P:101325,v.N:1.0,v.X('CU'):xs,v.X('NI'):xs},calc_opts={'pdens':pdens})
 a,n=np.argwhere(np.add.outer(np.arange(k+1),np.arange(k+1))<=k).T
 def take(key):return w[key].values[0,0,0,a,n]
 assert w.GM.dims==('N','P','T','X_CU','X_NI')
 g=dict(CU=xs[a],NI=xs[n],phase=take('Phase'),amount=take('NP'),xphase=take('X'),mu=take('MU'),GM=take('GM'))
 print(m,k,T,round(time.time()-t,1),'s',collections.Counter(g['phase'].ravel()),'missing',np.isnan(g['GM']).sum(),flush=True)
 np.savez_compressed(out/f'grid_{m}_{T:g}.npz',**g)
if __name__=='__main__':grid(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]))
