"""Frozen geometric force probes. These are single-frame diagnostics only."""
import numpy as np
import itertools
def geometry(y,c,z,radii=None):
    delta=y[None,:,:]-y[:,None,:]
    s=delta@np.linalg.inv(c)
    delta=(s-np.rint(s))@c
    distances=np.linalg.norm(delta,axis=-1)
    ng=np.argsort(distances,axis=1)[:,1:]
    for i,j in enumerate(ng):
        if radii is None:
            j=j[:12]
        else:
            j=j[distances[i,j]<radii[z[i],z[j]]]
        assert distances[i,j].max()<.5/np.linalg.norm(np.linalg.inv(c),axis=0).max()
        d=delta[i,j]
        R=d.mean(0)
        Rs=np.sqrt(np.mean(np.sum((d-R)**2,axis=1)))
        if np.any(z[j]==40) and np.any(z[j]==29):
            e=d[z[j]==40].mean(0)-d[z[j]==29].mean(0)
            if np.linalg.norm(e)>=.15*Rs:
                e/=np.linalg.norm(e)
                yield 'offset',i,np.array([i]),e[None,:],-R@e/Rs
        if z[i]==40 or len(j)!=12:continue
        # Trial five-fold ring axes from opposing poles, ranked without measuring torsion.
        r=d/np.linalg.norm(d,axis=1)[:,None]
        best=None
        for p,q in itertools.combinations(range(12),2):
            cosine=r[p]@r[q]
            if cosine>-.75:continue
            axis=r[q]-r[p];axis/=np.linalg.norm(axis)
            other=np.delete(np.arange(12),[p,q])
            rings=other[np.argsort(d[other]@axis)].reshape(2,5)
            v=d[rings]
            cent=v.mean(1)
            u=cent[1]-cent[0]
            if np.linalg.norm(u)<.6*Rs:continue
            u/=np.linalg.norm(u)
            tangent=np.cross(u,v-cent[:,None,:])
            rad=np.linalg.norm(tangent,axis=2)
            if rad.min()<.25*Rs:continue
            angle0=tangent[0,0]/rad[0,0]
            complex_az=(tangent@angle0+1j*(tangent@np.cross(u,angle0)))/rad
            psi=(complex_az**5).mean(axis=1)
            score=1+cosine+1-axis@u+np.mean(((v-cent[:,None,:])@u)**2)/Rs**2+np.mean(rad.std(axis=1)**2)/Rs**2+np.mean(np.linalg.norm(np.cross(cent,u),axis=1)**2)/Rs**2+np.mean(1-abs(psi))
            if best is None or score<best[0]:best=score,psi,rings,tangent
        if best is None:continue
        score,psi,rings,tangent=best
        if np.min(abs(psi))<.75:continue
        tangent[0]*=-1
        tangent/=np.linalg.norm(tangent)
        yield 'twist5',i,j[rings.ravel()],tangent.reshape(-1,3),np.angle(-psi[1]*psi[0].conjugate())/5.
if __name__=='__main__':
    from pathlib import Path
    import csv
    ref=np.load('reference/nomad/cu46zr46al8.npz')
    models=['dpa','mat-flash','mat-flash-omat','mat-pro','mat-pro-omat']
    forces={'DFT':ref['forces']}
    for m in models:
        r=np.load(f'results/{m}-cu46zr46al8.npz')
        assert np.array_equal(r['id'],ref['id'])
        forces[m]=r['forces']
    import sys
    method=sys.argv[1] if len(sys.argv)>1 else 'nearest12'
    edges=None if method=='nearest12' else np.load('configs/'+method+'.npy')
    with open('results/mode_'+method+'.csv','w',newline='') as of:
        wr=csv.writer(of)
        wr.writerow(['frame','parent','step','mode','center','Z','coordinate']+list(forces))
        for n,(y,c) in enumerate(zip(ref['xyz'],ref['cell'])):
            for mode,i,ids,vec,q in geometry(y,c,ref['z'],edges):
                assert abs((vec**2).sum()-1)<1.e-10
                wr.writerow([n,ref['parent'][n],ref['step'][n],mode,i,ref['z'][i],q]+[np.sum(f[n,ids,:]*vec) for f in forces.values()])
