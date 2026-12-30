"""Finite phase lists and explicit continuous solution fields. Retrospective only."""
from round9.w10.plan import *
from round9.w03.yb import direct
from scipy.optimize import root
C=['xNi','xP','xTa']
def fields(r,z,q):
    for name,b in r.groupby('phase',sort=False):
        a=b[C].values[0];v=b[C].values[-1]-a
        assert 1<=len(b)<=2
        t=0. if len(b)==1 else float(np.clip(((z-a)*v@q)/(v**2@q),0,1))
        yield name,t,a+t*v,float((a+t*v-z)**2@q)
def score(X,Z):
    return -100*abs(X[:,None]-np.array(Z)).max(2).min(1)
def section():
    registration()
    R0,V=tables()
    x=inputs();X=x[x.system==s2].iloc[:,2:5].values
    r=pd.read_csv(A/'Ni-P-Ta.csv');o=pd.read_csv(A/'Ni-P-Ta_options.csv')
    r0=r.copy()
    m=predict_h_phase(s2,R0,V,r[C].values)
    G=np.array(m['centres']['H']);radius=np.array(m['radii']);q=radius/radius.mean()
    alpha=q+1/((1/q).sum()-1/q)
    checks=[];out=[];nuisance=[];grid=[];sample=[]
    assert len(r)==34 and len(r.phase.unique())==22 and set(o.phase)=={'TaNi','TaNi2P','Ta5Ni4P4'}
    for mask in range(8):
        names=[k for i,k in enumerate(['TaNi','TaNi2P','Ta5Ni4P4'])if mask&(1<<i)]
        r=pd.concat([r0[~r0.phase.isin(names)],o[o.phase.isin(names)]],ignore_index=True)
        g=r[C].values
        assert len(g)==34 and np.max(abs(g.sum(1)-1))<1e-10 and g.min()==0 and max(g[:,1])<.667
        model=predict_h_phase(s2,R0,V,g)
        assert np.array_equal(G,model['centres']['H'])
        a,b=r.loc[r.phase=='TaP',C].values
        v=b-a;y=r.loc[r.phase=='Ta5P3',C].values[0]
        Zall=[]
        for mode in ['ends','segments']:
            Z=[]
            for j,h in enumerate(G):
                if mode=='ends'or j==0:
                    z,p,n,u=direct(h,g,radius)
                    assert np.max(abs(z-model['centres']['H15'][j]))<1e-9
                    assert np.max(abs(p-model['details']['H15'][j]['products']))<1e-8
                    z1=direct(h,np.vstack([g,[0,1,0]]),radius)[0]
                    assert np.max(abs(z-z1))<1e-10
                    assert set(r.phase.iloc[n])==({'TaP'}if j==0 else {'TaP','Ta5P3'})
                    t=1.;w=float(sum(vv for ii,vv in zip(n,u)if r.phase.iloc[ii]=='TaP'))
                else:
                    # Interior on TaP solid solution AND coexistence with Ta5P3.
                    def system(k):
                        t,w=k
                        b1=a+t*v;z=(h-f*(w*b1+(1-w)*y))/(1-f)
                        return np.array([(b1-z)*v@q,((y-z)**2-(b1-z)**2)@q])
                    sol=root(system,[.7,.5],tol=1e-12)
                    t,w=sol.x
                    assert 0<t<1 and 0<w<1 and max(abs(system(sol.x)))<1e-12
                    p=w*(a+t*v)+(1-w)*y;z=(h-f*p)/(1-f)
                assert min(z)>1e-7 and abs(sum(z)-1)<1e-10
                assert np.max(abs(h-f*p-(1-f)*z))<1e-12
                u=a+t*v
                assert max(abs(p-w*u-(1-w)*y))<1e-11
                L=(u-z)**2@q
                if 1-w>1e-8:assert abs(L-(y-z)**2@q)<1e-11
                vals=[v1[-1]for v1 in fields(r,z,q)]
                assert min((g-z)**2@q)>=L-1e-11
                if mode=='segments'or j==0:assert min(vals)>=L-1e-11
                else:assert (min(vals)-L)<-.001
                for name,t0,b0,d0 in fields(r,z,q):
                    checks.append([mask,mode,j+1,name,t0,*b0,d0-L])
                hi=z+np.sqrt(L/alpha)
                assert hi[1]<2/3
                Z.append(z)
                out.append([mask,mode,j+1,*h,*z,*p,w,t,t*.18,L,min(vals)-L,*hi])
            Zall.append(np.array(Z))
            s=score(X,Z)
            assert np.allclose(s,score(X,Z[1:]),atol=1e-10,rtol=0)
            assert abs(s[1]-s[0]-2.2)<1e-10
            if mode=='ends':assert np.max(abs(s-score_compositions(X,model,elements=s2)['H15']))<1e-9
            sample.append([mask,mode,*s,s[1]-s[0]])
        if mask==0:base=np.array(Zall)
        assert np.max(abs(base-np.array(Zall)))<1e-10
    r=r0;g=r[C].values
    for steps in (1,2,4,8,16,32,64,128,256):
        t=np.linspace(0,1,steps+1)[1:-1,None]
        # Refine the one relevant field and check every other segment analytically.
        gg=np.vstack([g,a+t*v])
        order=np.argsort((gg-G[1])**2@q)
        z,p,n,u=direct(G[1],gg[order],radius)
        loss=min((gg-z)**2@q)
        gap=min(b[-1]for b in fields(r,z,q))-loss
        assert gap<=1e-10 and gap>=-v**2@q/(4*steps**2)-1e-10
        grid.append([steps,*z,*score(X,[base[0,0],z]),max(abs(z-base[1,1])),gap])
    assert grid[-1][-2]<5e-5
    for index in range(19):
        # Hypothetical restricted endpoint; no such observations are inferred.
        v0=g.copy();v0[(r.phase=='TaP')&(r['index']==1)]=[index/200,.5,.5-index/200]
        v0=np.unique(v0,axis=0);Z=[]
        for j,h in enumerate(G):
            order=np.argsort((v0-h)**2@q);g0=v0[order]
            z,p,n,t=direct(h,g0,radius)
            Z.append(z)
            label='|'.join(','.join('%.7g'%u for u in g0[k])for k in n)
            nuisance.append([index/100,j+1,*z,*p,label,'|'.join('%.9g'%u for u in t),*score(X,[z])])
        if index==18:assert np.max(abs(Z-base[0]))<1e-10
    for name,cols,rows in [
        ('phosphides','mask mode centre hNi hP hTa zNi zP zTa pNi pP pTa wTaP t substitution loss segment_gap Ni_max P_max Ta_max',out),
        ('projection','mask mode centre phase t xNi xP xTa loss_minus_active',checks),
        ('point_scores','mask mode P2 P5 delta',sample),
        ('grid','steps zNi zP zTa P2 P5 max_error segment_gap',grid),
        ('sensitivity','substitution centre zNi zP zTa pNi pP pTa support weights P2 P5',nuisance)]:
        emit(name,pd.DataFrame(rows,columns=cols.split()))
    print('Ni-P-Ta',len(out),len(checks),'centres, projections. Sample scores:',sample[:2])
    print('P_max',np.array([v[-2]for v in out[:4]]),'grid',grid[-1])
if __name__=='__main__':section()
