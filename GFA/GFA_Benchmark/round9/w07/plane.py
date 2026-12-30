"""Fixed H and f for Ca-Mg-Pd. Exact coordinate projections for all finite extensions.
Check finite combinations of separately labelled phase hypotheses. Offline only."""
from round8.strict import P,prev,R,js,sha,lock,write,save,win,top
from round9.w03.yb import direct
from round9.w04.geometry import coord
from gfa_bench.phys_phases import _hull_calc,redistribute
from datetime import datetime,timezone
import sys,numpy as np,pandas as pd
from itertools import combinations,product
D=P('round9/w07');A=D/'phase';S='Ca-Mg-Pd';E=S.split('-');f=.15
model=prev/'structural/models.json';old=D.parent/'w04/phase/scenarios.csv'
def register():
    lock();p=D/'plan.json';c=D/'plan.sha256'
    if '--register'in sys.argv:
        assert not p.exists()and not c.exists()
        files=[model,A/'scenarios.csv',old,D/'plane.py',P('round9/w04/geometry.py'),P('round9/w03/yb.py'),P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py'),
              *[A/u for u in ['z13hal.pdf','z13hal_p4.png','ca92_zoom.png','ic6b01124_si_001.pdf','ic6b01124_si_002.cif','s3Recent.pdf']],
              R/'observations.csv',R/'predictions.csv']
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),scope='Retrospective Ca-Mg-Pd, fixed centres H and f=0.15. Nine Laws17 observations. Assess effects of all separate Cartesian alternatives for CaPdMg2, CaPd2, CaPd5, Ca9Pd and Mg-Pd data from w04, and every single omission. Alternative temperatures are stress tests only, not coexisting phases. Check exact coordinate projections for any extension preserving either all original points, pure vertices plus the CaPd and CaPd2 binary pair, or pure vertices plus CaPd only. Include hypothetical witnesses strictly outside physical registry. Identify whether a single centre controls recommendations for all extensions and whether the new evidence affects that centre. Investigate full shift in scores, not only the ranking. No fit or selection by measured values. Existing R8 observations inspected and known before study.',sha256={x.as_posix():sha(x)for x in files}))
        c.write_text(sha(p),encoding='ascii')
    assert sha(p)==c.read_text()
    for name,h in js(p)['sha256'].items():assert sha(name)==h,name
def table(n,rows,cols):
    a=pd.DataFrame(rows,columns=cols.split());path=D/(n+'.csv')
    if '--register'in sys.argv:save(a,path)
    b=pd.read_csv(path,keep_default_na=False,float_precision='round_trip')
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=0,atol=1e-9)
    return a
def data():
    m=js(model)['core'][S];assert m['elements']==E
    pts=pd.DataFrame(m['phases'],index=m['phase_names'],columns=E)
    assert len(pts)==24 and pts.index.is_unique
    for k,v in pts.iterrows():np.testing.assert_allclose(coord(k,E),v,rtol=0,atol=1.e-11)
    r=np.array(m['radii']);H=np.array(m['centres']['H'])
    obs=pd.read_csv(R/'observations.csv').query('system==@S').reset_index(drop=True)
    ref=pd.read_csv(R/'predictions.csv').set_index('obs_id').loc[obs.obs_id]
    x=obs[['x1','x2','x3']].values;y=obs.low.values;i,j=np.where(y[:,None]<y)
    assert len(x)==9 and len(i)==29 and obs.source.unique().tolist()==['Laws17']
    assert x[:,0].max()<=.1250001 and x[:,2].max()<=.250001
    return m,r,H,pts,obs,x,y,i,j,ref
B=np.array([[1.,0.],[0.,1.],[-1.,-1.]]);e=np.array([0.,0.,1.])
def intersect(h,q,a):
    # x0,x1 are free. z = e+B x. D is the squared q-norm.
    # Each known a_j gives a filled ellipse with common metric M.
    M=B.T@(q[:,None]*B);inv=np.linalg.inv(M)
    mu=((h-f*f*a)/(1-f*f))[:,:2]
    r2=(f/(1-f*f))**2*((a-h)**2@q)
    low=np.zeros(3);high=h/(1-f)
    lines=[(B[j],v[j]-e[j])for j in range(3)for v in (low,high)]
    test=[]
    def ends(j,v,t):
        # Intersect ellipse j with v.x=t in the affine plane.
        d=inv@v;den=v@d
        assert den>1e-20
        c=mu[j]+d*((t-v@mu[j])/den)
        sq=r2[j]-(c-mu[j])@M@(c-mu[j])
        if sq>=-1.e-13:
            perp=np.array([-v[1],v[0]])
            off=np.sqrt(max(0,sq)/(perp@M@perp))*perp
            test.extend([c+off,c-off])
    for j in range(len(a)):
        for v in B:
            t=inv@v;step=np.sqrt(r2[j]/(v@t))*t
            test.extend([mu[j]-step,mu[j]+step])
        for v,t in lines:ends(j,v,t)
        for l in range(j):
            v=2*M@(mu[l]-mu[j])
            t=r2[j]-r2[l]+mu[l]@M@mu[l]-mu[j]@M@mu[j]
            ends(j,v,t)
    for (v,t),(w,u) in combinations(lines,2):
        mat=np.array([v,w])
        if abs(np.linalg.det(mat))>1.e-12:test.append(np.linalg.solve(mat,[t,u]))
    z=e+np.asarray(test)@B.T
    p=(h-(1-f)*z)/f
    margins=((z[:,None,:]-a[None,:,:])**2@q)-((z-p)**2@q)[:,None]
    ix=(z.min(1)>0)&(p.min(1)>=-1e-10)&(margins.min(1)>=-1e-10)
    assert ix.any()
    return z[ix],p[ix],margins[ix]
def projection(r,H,pts,obs,x):
    q=r/r.mean();k=q+1/(np.sum(1/q)-1/q)
    sets={'all':pts,'binary_pair':pts.loc[E+['CaPd2','CaPd']],'CaPd_only':pts.loc[E+['CaPd']]}
    detail=[];summary=[];per=[]
    for case,base in sets.items():
        lim=[]
        for c,h in enumerate(H):
            # A shift towards the Mg-free binary is feasible even at z_Mg=0.
            assert h[0]>f and h[2]>f and base.loc['CaPd','Mg']==0
            a0=base.loc['CaPd'].values
            lo=(h-f*f*a0)/(1-f*f)-f*np.sqrt((h-a0)**2@q/k)/(1-f*f)
            assert lo.min()>0
            z,p,gap=intersect(h,q,base.values)
            lim.append((z.min(0),z.max(0)))
            for l,el in enumerate(E):
                for sign,ix in [('min',np.argmin(z[:,l])),('max',np.argmax(z[:,l]))]:
                    v=p[ix].clip(0);v=v/v.sum()
                    # Constructing just this one extra point suffices at this centre.
                    test=np.vstack((v,base.values))
                    zz,product0,idx,w=direct(h,test,r)
                    assert max(abs(zz-z[ix]))<1.e-9 and min(gap[ix])>-1.e-10
                    res=abs(h-(1-f)*zz-f*product0).max();assert res<1.e-12
                    ties=','.join(base.index[gap[ix]<1.e-9])
                    detail.append([case,c+1,el,sign,z[ix,l],*z[ix],*v,ties,gap[ix].min(),res,'synthetic certificate only'])
        (a1,b1),(a2,b2)=lim
        # Sufficient region for score=100*(z1_Mg-X_Mg), independently of z2.
        assert a1[1]>b2[1]
        corner=np.array([min(a1[0],a2[0]),min(a1[2],a2[2])])
        assert np.min(corner-x[:,[0,2]])>0
        summary.append([case,*a1,*b1,*a2,*b2,*(corner-x[:,[0,2]].max(0)),a1[1]-b2[1],100*(a1[1]-H[0,1]),100*(b1[1]-H[0,1])])
        for i,xx in enumerate(x):per.append([case,obs.formula.iat[i],100*(H[0,1]-xx[1]),100*(a1[1]-xx[1]),100*(b1[1]-xx[1])])
    table('proof',detail,'case centre el side bound z_Ca z_Mg z_Pd p_Ca p_Mg p_Pd tied gap balance status')
    table('range',per,'case formula H H15_low H15_high')
    s=table('limits',summary,'case Ca1min Mg1min Pd1min Ca1max Mg1max Pd1max Ca2min Mg2min Pd2min Ca2max Mg2max Pd2max marginCa marginPd marginMg low_shift high_shift')
    print(s.round(6).to_string(index=False))
def generate(pts):
    u=pd.read_csv(A/'scenarios.csv',keep_default_na=False)
    v=pd.read_csv(old,keep_default_na=False)
    assert len(u)==7 and set(u.system)=={S}
    sets=[]
    for n in ['Ca0.94Mg2.06Pd','CaPd2','CaPd5','Ca9Pd']:
        z=[('keep',[])]
        for t in u[u.replace_formula==n].itertuples():z.append((t.scenario,[(n,t.formula)]))
        if n in ('Ca9Pd','CaPd5'):z.append(('omit'+n,[(n,'')]))
        sets.append(z)
    sets.append([('keep',[])]+[(k,[(t.replace_formula,t.formula)for t in v[v.scenario==k].itertuples()])for k in ['Pd_refined','Pd_model','Pd_structures']])
    for group in product(*sets):
        t=pts.copy()
        for name,pairs in group:
            for oldname,newname in pairs:
                if oldname:t=t.drop(index=oldname)
                if newname:
                    assert newname not in t.index
                    t.loc[newname]=coord(newname,E)
        yield 'grid','+'.join(a for a,b in group if b)or'R8',t
    for n in pts.index:
        if n not in E:yield 'omission',n,pts.drop(index=n)
def finite(m,r,H,pts,x,y,i,j,ref):
    results=[];runs=[];baseline=[];q=r/r.mean()
    s=lambda z:-50*abs(x[:,None,:]-z).sum(2).min(1)
    sh=s(H);np.testing.assert_allclose(ref.H,sh,rtol=0,atol=1e-8)
    for t,name,p in generate(pts):
        a=p.to_numpy()
        assert len(a)==len(np.unique(a.round(10),axis=0))
        mod=dict(m,phases=a.tolist(),phase_names=list(p.index))
        _hull_calc(mod)
        Z=[]
        for ix,h in enumerate(H):
            u=redistribute(h,r,mod['planes'],f=f);assert u['status']=='ok'
            refz=np.array(u['at_frac']);order=np.argsort((a-refz)**2@q)
            z,w,idx,frac=direct(h,a[order],r)
            delta=abs(z-refz).max();b=abs(h-(1-f)*z-f*w).max()
            assert delta<1e-7 and b<1e-11
            if name=='R8':baseline.append(z)
            Z.append(z)
            runs.append([t,name,ix+1,*z,*w,','.join(p.index[order[idx]]),','.join('%.10g'%val for val in frac),delta,b])
        Z=np.array(Z);yhat=s(Z)
        if name=='R8':np.testing.assert_allclose(ref.structural_core,yhat,rtol=0,atol=1e-7)
        assert np.ptp(yhat-sh)<1e-8
        gain=yhat[j]-yhat[i];eq=(abs(gain)<1e-9).sum()
        results.append([t,name,len(a)-3,np.max(abs(Z-baseline)),yhat[0]-sh[0],(gain>1e-9).sum(),eq,(gain< -1e-9).sum(),win(yhat,i,j)/len(i),top(yhat,2,y==y.max())])
    assert len(results)==3*4*4*2*4+21
    x=table('cases',results,'type case compounds max_move shift wins ties loss C Hit2')
    table('centres',runs,'type case centre Ca Mg Pd p_Ca p_Mg p_Pd support weights max_error balance')
    print(x.groupby('type').agg({'shift':['min','max','size'],'C':['min','max'],'Hit2':['min','max']}).to_string())
def main():
    register();m,r,H,pts,obs,x,y,i,j,ref=data()
    projection(r,H,pts,obs,x)
    finite(m,r,H,pts,x,y,i,j,ref)
if __name__=='__main__':main()
