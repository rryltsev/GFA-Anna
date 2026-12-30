"""Post hoc bound for arbitrary added Ce-poor sites, fixed R8 structural background and f."""
from round9.w12.design import design,A,D,R,js,P
from round9.w12.cerr import read,point,save,rd
import pandas as pd,numpy as np,sys
def main(record=False):
    design()
    m=js(P('round7/structural/models.json'))['core']['Ce-Cu-Ga']
    r=np.array(m['radii']);q=r/r.mean()
    f=.15;qc,qu,qg=q
    h=np.array(m['centres']['H'])
    reg=read('phase_points').set_index('formula')[['x1','x2','x3']]
    data=pd.read_csv(D/'Ce_centres.csv').iloc[:2]
    assert data.support.tolist()==['CuCe','Ce3Ga2,CeCuGa']
    z0=data[['Ce','Cu','Ga']].to_numpy()
    assert data.gap_whole_wedge.iloc[0]>.015
    assert z0[0,0]>1/3 and z0[1,0]>1/3
    z=z0[1]
    a=reg.loc['CeCuGa'].values;b=reg.loc['Ce3Ga2'].values
    val=(a-z)**2@q
    def line(v,w):
        d=w-v
        return np.clip(((z-v)*q)@d/((d*q)@d),0.,1.)
    c=a+[0,-1/3,1/3];d=a+[0,1/3,-1/3];o=c+line(c,d)*(d-c)
    assert 0<line(c,d)<1 and abs(o[0]-1/3)<1.e-12
    assert np.allclose(read('observations').x1,.70,atol=1.e-12,rtol=0)
    assert max(abs(a-[1/3,1/3,1/3]))<1.e-12 and max(abs(b-[.6,0,.4]))<1.e-12
    assert abs(.6-a[0]-.8*a[1])<1.e-12
    gap=val-(o-z)**2@q
    assert gap>0 and abs(gap+data.gap_whole_wedge.iloc[1])<1.e-12
    # Old dual objective min of quadratics with curvature -2(1-f) diag(q).
    # New optimum value >= old optimum minus f*gap; new objective <= old objective pointwise.
    rho=np.sqrt(f*gap/(1-f))+1e-11
    dist=rho/np.sqrt(q)
    assert np.min(z-dist)>0 and z[0]-dist[0]>1/3
    # If an old site is not A or B, compare its distance to A over this ellipsoid.
    other=reg.drop(index=['CeCuGa','Ce3Ga2'])
    separation=((other-z)**2@q-val-2*rho*np.sqrt((other-a)**2@q))
    assert separation.min()>0
    # Every new point a+(-d,c,d-c), d>=0,c>=0, is farther than A for nonzero (c,d).
    dc=qg*(a[2]-z[2])-qc*(a[0]-z[0])-rho*np.sqrt(qg+qc)
    du=qu*(a[1]-z[1])-qg*(a[2]-z[2])-rho*np.sqrt(qu+qg)
    assert min(dc,du)>0
    # Cu decrease t>0 implies Ce increase >=0.8*t by balance and supporting product constraints.
    # D(A)-D(B)>=s*t. At least one site in the wedge must be active (z != rest point of B).
    diff=(b-a)*q
    assert diff[0]>diff[2] and diff[1]<diff[2]
    slope=2*(.8*(diff[0]-diff[2])+diff[2]-diff[1])
    assert np.linalg.norm((h[1]-f*b)/(1-f)-z)>np.linalg.norm(dist)
    # Distance improvement due to projection onto Ce=1/3. Orthogonal projection onto
    # this affine line cannot expand motion measured in the q norm.
    bound=(np.sqrt(gap)+rho)**2
    lower=z[1]-bound/slope;upper=z[1]+dist[1]
    assert .22<lower<upper<.24 and z[2]-dist[2]>.15 and z[0]+dist[0]<.70
    # First centre scores <= -100*(.70-z1_Ce). Upper bound on all distances via second.
    max_d=.70-z[0]+dist[0]+.26-lower
    assert .70-z0[0,0]>max_d
    assert sorted(np.round(read('observations').x2.to_numpy(),6))==[.15,.17,.18,.19,.20,.22,.24,.26]
    cert=dict(old_gap=gap,rho=rho,old_spare=separation.min(),dc=dc,du=du,slope=slope,ceil=bound,Cu_lower=lower,Cu_upper=upper,Ce_min=z[0]-dist[0],Ce_max=z[0]+dist[0],Ga_min=z[2]-dist[2],worst_distance=max_d)
    save(pd.DataFrame([cert]),'Ce_certificate',record)
    out=[]
    for nm in ['Ce_segment600','Ce_segment']:
        v=rd(A/(nm+'.csv'));p0,p1=map(point,v.formula)
        assert np.allclose([p0[0],p1[0]],[.2,.2])
        for k,y in enumerate(z0):
            delta=p1-p0
            u=np.clip(((y-p0)*q)@delta/(delta**2@q),0,1)
            loss=(y-p0-u*delta)**2@q
            gap=loss-min((reg-y)**2@q)
            assert gap>0
            out.append([v.T_C.iloc[0],v.DOI.iloc[0],k+1,*v.x.tolist(),u,gap])
    save(pd.DataFrame(out,columns='T_C DOI centre x_lo x_hi fraction gap'.split()),'Ce_temperatures',record)
    print('Cu interval',lower,upper,'Ce ±',dist[0])
if __name__=='__main__':main('--record'in sys.argv)
