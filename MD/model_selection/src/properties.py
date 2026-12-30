"""Short trajectory checks and partial RDFs. No TLS inference."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from itertools import combinations_with_replacement
from math import pi
def density_references():
    mass=(.45*91.224+.47*63.546+.08*26.9815385)*1.66053906660
    v=6.62607015e-34/3.70e-5*1.e30
    return {'CuP2':(mass/(v*(1+7.03e-5*(1300-1190))),mass/(v*(1+7.03e-5*(1300-1163)))),
            'NiRef':(6.39-.000292*(1300-1287),6.23/(1+4.87e-5*(1300-1248))),
            'Ni50':(7.67-.000377*1665,np.nan)}
def rdf(a,tag,model):
    # Position arrays are continuous, boxes cubic. Like species count distinct pairs.
    r=np.arange(0,5.51,.02)
    rc=.5*(r[1:]+r[:-1])
    nm={13:'Al',40:'Zr',28:'Ni',29:'Cu'}
    z=a['z'];y=a['xyz'][200:];L=a['L'][200:]
    assert np.min(L)>2*max(r)
    i,j=np.triu_indices(len(z),1)
    v=y[:,i]-y[:,j]
    h=L[:,None,None]
    d=np.linalg.norm(v-h*np.rint(v/h),axis=-1)
    tab={'r_A':rc}
    summary=[]
    for p,q in combinations_with_replacement(sorted(set(z),reverse=True),2):
        mask=((z[i]==p)&(z[j]==q))|((z[i]==q)&(z[j]==p))
        if not mask.sum():continue
        key=nm[p]+'-'+nm[q]
        counts=np.histogram(d[:,mask].ravel(),bins=r)[0]
        g=counts/(mask.sum()*(4*pi/3)*np.diff(r**3)*np.sum(1/L**3))
        tab[key]=g
        for s in [.04,.06,.08]:
            ga=gaussian_filter1d(g,s/.02)
            k=np.argmax(ga*(rc>2.05)*(rc<3.6))
            peak=rc[k]+.01*(ga[k-1]-ga[k+1])/(ga[k-1]+ga[k+1]-2*ga[k])
            gr=ga*rc**2
            ix=find_peaks(-gr,prominence=.025*gr[k])[0]
            ix=ix[(rc[ix]>peak+.3)&(rc[ix]<peak+1.6)]
            cut=rc[ix[0]] if len(ix) else np.nan
            cn=(counts[rc<=cut].sum()*(1+int(p==q))/len(y)/(z==p).sum()) if len(ix) else np.nan
            ref={'Zr-Zr':3.25,'Ni-Ni':2.52,'Zr-Ni':2.68}.get(key,np.nan) if tag=='Ni50' else np.nan
            summary.append(dict(model=model,tag=tag,pair=key,sigma_A=s,peak_A=peak,rmin_r2g=cut,CN=cn,reference_A=ref))
    pd.DataFrame(tab).to_csv(f'results/gr_{model}_{tag}.csv',index=False)
    return summary
def main():
    rows=[];peaks=[];blocks=[]
    for path in sorted(Path('runs').glob('*-1.npz')):
        m,tag,rep=path.stem.rsplit('-',2)
        a=dict(np.load(path))
        assert str(a['origin'])=='real_md'
        q=a['thermo'][200:]
        mass=np.mean(a['masses'])*1.66053906660
        assert np.allclose(a['L'][200:]**3/len(a['z']),q[:,3]) and len(q)==300
        ref,alt=density_references()[tag]
        rho=mass/np.mean(q[:,3])
        t=q.reshape(6,-1,5).mean(axis=1)
        rhos=mass/t[:,3]
        for k,ar in enumerate(t):
            blocks.append(dict(model=m,tag=tag,block=k+1,T_K=ar[1],U_eV_atom=ar[2],V_A3_atom=ar[3],density=rhos[k],acceptance=ar[4]))
        rows.append(dict(run_id=path.stem,origin=str(a['origin']),model=m,tag=tag,rep=rep,seed=int(a['seed']),engine=str(a['engine']),N=len(a['z']),dt_fs=float(a['dt']),ps=10,sample_ps=6,T_set=int(a['temperature']),T_K=q[:,1].mean(),density=rho,block_SE=rhos.std(ddof=1)/np.sqrt(6),ref=ref,err_percent=(rho/ref-1)*100,ref_alt=alt,err_alt_percent=(rho/alt-1)*100,acceptance=q[:,4].mean(),seconds=float(a['elapsed']),delta_U_last_first_third=t[-2:,2].mean()-t[:2,2].mean(),inversion_max=a['parity'][3:,2].max(),status='screening_only'))
        rows[-1].update(engine='Triton2 .pt2' if m=='dpa' else 'HyFF fast',T_ASE_K=q[:,1].mean()*(len(a['z'])-1)/len(a['z']))
        peaks+=rdf(a,tag,m)
    for title,table in [('pilot_runs',rows),('blocks',blocks),('peaks',peaks)]:
        pd.DataFrame(table).to_csv('results/'+title+'.csv',index=False,float_format='%.9g')
    print(pd.DataFrame(rows)[['model','tag','T_K','density','block_SE','ref','err_percent','ref_alt','err_alt_percent']].to_string(index=False))
    print(pd.DataFrame(peaks).query("tag=='Ni50' and sigma_A==.06").to_string(index=False))
if __name__=='__main__':main()
