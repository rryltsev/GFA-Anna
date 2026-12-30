"""Minimize P independently and compute paired changes in error by system."""
from pilot import *
from scipy.optimize import minimize
from scipy.special import softmax
def p_point(s):
    m=System(s)
    f=lambda u:m.P(softmax(np.r_[u,0.]))
    pts=tri(130,.1)
    vals=m.P(pts)
    best=pts[vals.argmin()]
    z=minimize(f,np.log(best[:2]/best[-1]),method='Nelder-Mead',options=dict(xatol=1.e-9,fatol=1.e-12))
    x=softmax(np.r_[z.x,0.])
    assert m.P(x)<=vals.min()+1.e-9
    return x
def main():
    loc={s:p_point(s) for s in systems}
    rows=[dict(system=s,series=i,at=fmt(loc[s]),**metric(loc[s][None,:],g,d)) for s,i,g,d in observations()]
    write('P_detail',rows)
    a=pd.DataFrame(rows)
    print('P',a.groupby('system')[['distance','C']].mean().mean(),a.hit5.sum())
    x={}
    for t in ['Gallego','Toop']:
        x[t]=get('printed').query("rule=='rank12' and version==@t").groupby('system').distance.mean()
    for t in ['A0','alpha','third']:
        x[t]=get(t+'_detail').query("method=='rank12'").groupby('system').distance.mean()
    r=pd.DataFrame(x)
    for b in ['Gallego','Toop','A0']:
        r['diff_vs_'+b]=r.third-r[b]
    print(r.round(3).to_string())
    print(r.mean())
    write('paired_by_system',r.reset_index())
if __name__=='__main__': main()
