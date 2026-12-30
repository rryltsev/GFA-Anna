"""Retrospective rank bounds for La-(Al,C) at ten percent carbon.
All extrema through the ellipse characterization in w07, checked via direct solving.
The material balance by itself also implies a monotonicity obstruction."""
from round8.strict import P,prev,R,data,historic,normalize,key,parse,write,js,sha,lock,save,win,top
from round9.w07.plane import intersect,direct,f,pd,np
from round9.w04.geometry import coord
from gfa_bench.phys_phases import _hull_calc,redistribute
from datetime import datetime,timezone
import sys
D=P('round9/w08');S='Al-C-La';E=S.split('-')
model=prev/'structural/models.json'
def register():
    lock();p=D/'plan.json';c=D/'plan.sha256'
    if '--register'in sys.argv:
        assert not p.exists()and not c.exists()
        files=[model,D/'carbon.py',P('round9/w07/plane.py'),P('round9/w04/geometry.py'),P('round9/w03/yb.py'),P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py'),P('round6/phases/structural.csv'),R/'observations.csv',R/'predictions.csv']
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),scope='Retrospective Al-C-La. Five known Zhang14LaC observations. Original f=0.15, two H centres and radii. Evaluate all 2048 subsets with three vertices mandatory. Find extrema of each centre under arbitrary additions preserving only pure vertices, all R8 or a single R8 compound. Determine exact constraints on discrimination and the worst case for C and Hit2. Explicit mathematical witnesses kept out of experimental records. Later test structural replacement alternatives separately without reference to impact on metrics. Snapshot taken after a dry run, before the additional replacement calculations. Not a blind study.',sha256={x.as_posix():sha(x)for x in files}))
        c.write_text(sha(p),encoding='ascii')
    assert sha(p)==c.read_text()
    for name,h in js(p)['sha256'].items():assert sha(name)==h,name
def table(name,cols,rows):
    a=pd.DataFrame(rows,columns=cols.split());file=D/(name+'.csv')
    if '--register'in sys.argv:
        assert not file.exists()
        save(a,file)
    pd.testing.assert_frame_equal(a,pd.read_csv(file,dtype=str,keep_default_na=False).astype({c:float for c in a if a[c].dtype.kind in 'iuf'}),check_dtype=False,atol=1e-9,rtol=0)
    return a
def inputs():
    m=js(model)['core'][S];assert m['elements']==E
    pts=pd.DataFrame(m['phases'],index=m['phase_names'],columns=E)
    assert len(pts)==14 and pts.index.is_unique and f==.15
    for k,v in pts.iterrows():np.testing.assert_allclose(coord(k,E),v,rtol=0,atol=1.e-11)
    r=np.array(m['radii']);H=np.array(m['centres']['H'])
    obs=pd.read_csv(R/'observations.csv').query('system==@S').reset_index(drop=True)
    ref=pd.read_csv(R/'predictions.csv').set_index('obs_id').loc[obs.obs_id]
    x=obs[['x1','x2','x3']].values;y=obs.low.values;i,j=np.where(y[:,None]<y)
    assert len(x)==5 and len(i)==6 and obs.source.unique().tolist()==['Zhang14LaC']
    assert y.tolist()==[3,3,3,2,2]and np.max(abs(x[:,1]-.10))<1e-9 and np.diff(x[:,2]).min()>.02499999
    return m,r,H,pts,obs,x,y,i,j,ref
def stats(z,x,y,i,j):
    a=100*abs(x[:,None,:]-z).sum(2)/2
    assert np.min(a[:,0]-a[:,1])>1.e-8
    s=-a.min(1)
    simple=-100*((z[1,1]-.10)+np.maximum(0,z[1,2]-x[:,2]))
    np.testing.assert_allclose(s,simple,rtol=0,atol=1.e-8)
    assert min(np.diff(s))>-1.e-8
    delta=s[j]-s[i]
    return s,[(delta>1.e-8).sum(),(abs(delta)<=1.e-8).sum(),(delta< -1.e-8).sum(),win(s,i,j)/len(i),top(s,2,y==y.max())]
def solve(t,h,r,dual=False):
    a=t.values;q=r/r.mean()
    if dual:
        m=dict(phases=a.tolist(),radii=r.tolist(),phase_names=list(t.index),elements=E)
        _hull_calc(m)
        rec=redistribute(h,r,m['planes'],f=f);assert rec['status']=='ok'
        u=np.array(rec['at_frac']);order=np.argsort((a-u)**2@q)
    else:order=np.arange(len(t))
    z,p,ix,w=direct(h,a[order],r)
    err=np.max(abs(u-z))if dual else 0.
    balance=np.max(abs(h-(1-f)*z-f*p))
    gap=(a-z)**2@q
    assert err<1.e-7 and balance<1.e-11 and abs(gap[order[ix]]-gap.min()).max()<1e-10
    return z,p,','.join(t.index[order[ix]]),','.join('%.12g'%v for v in w),err,balance
def bounds(m,r,H,t,obs,x,y,i,j,ref):
    q=r/r.mean();k=q+1/(np.sum(1/q)-1/q)
    # Independently of optimality z_i is bounded by composition balance.
    lo=np.maximum(0,(H-f)/(1-f));hi=H/(1-f)
    assert hi[:,0].max()<x[:,0].min()and lo[:,1].min()>x[:,1].max()
    assert hi[0,2]<x[:,2].min()
    margin=min(lo[0,1]-hi[1,1],lo[0,1]-x[:,1].max()-x[:,0].max())
    assert margin>0
    print('Minimum separation from mass balance, at.%',100*margin)
    sH,vH=stats(H,x,y,i,j);np.testing.assert_allclose(ref.H,sH,atol=1e-8)
    a=t.loc['La'].values
    basic=(H-f*f*a-f*np.sqrt(((H-a)**2@q)[:,None]/k))/(1-f*f)
    # Motion towards La is feasible even at residual Al=0, the only possible zero.
    assert basic.min()>0 and H[:,2].min()>f
    proof=[];rows=[];cases=[];examples=[]
    names=list(t.drop(index=E).index)
    for key in ['vertices','all']+names:
        base=t.loc[E]if key=='vertices'else t if key=='all'else t.loc[E+[key]]
        vals=[]
        for c,h in enumerate(H):
            z,p,g=intersect(h,q,base.values)
            vals.append([*z.min(0),*z.max(0)])
            for axis,e in enumerate(E):
                for side,w in [('min',np.argmin(z[:,axis])),('max',np.argmax(z[:,axis]))]:
                    v=np.maximum(p[w],0);v/=v.sum()
                    trial=base.copy();trial.loc['formal_only']=v
                    ans=solve(trial,h,r)
                    err=max(abs(ans[0]-z[w]));assert err<1.e-9 and min(g[w])>-1.e-9
                    proof.append([key,c+1,e,side,z[w,axis],*z[w],*v,','.join(base.index[g[w]<1.e-9]),err,ans[-1],'mathematical only'])
                    if c==1 and e=='La'and side=='max':
                        sol=[solve(trial,b,r)for b in H]
                        Z=np.array([o[0]for o in sol]);s,st=stats(Z,x,y,i,j)
                        examples.append([key,*v,*Z.ravel(),*s,*st])
                        assert abs(max(s)-min(s)-100*max(0,z[w,axis]-x[0,2]))<1.e-8
            if c==1:
                assert z[:,2].max()<x[1,2]
                assert z[:,2].max()>x[0,2]or z[:,2].max()<x[0,2]-1.e-7
                # A flat score is feasible for every base by adding the R8 points.
                rich=z[:,2].max()>x[0,2]
                rows.append([key,len(base),*vals[0],*vals[1],100*(z[:,2].max()-x[0,2]),1/3 if rich else .5,.5,5/6 if rich else .9,.9])
    table('proof','base centre element side bound zAl zC zLa pAl pC pLa tied error balance status',proof)
    summary=table('limits','base phases Al1min C1min La1min Al1max C1max La1max Al2min C2min La2min Al2max C2max La2max La_excess Cmin Cmax Hit2min Hit2max',rows)
    ex=table('witness','base pAl pC pLa z1Al z1C z1La z2Al z2C z2La score1 score2 score3 score4 score5 correct tied reversed C Hit2',examples)
    np.testing.assert_allclose(ex.C,summary.Cmin,rtol=0,atol=1e-12)
    np.testing.assert_allclose(ex.Hit2,summary.Hit2min,rtol=0,atol=1e-12)
    print('Sufficient single retained phase:',','.join(summary.loc[(summary.phases==4)&(summary.Cmin==.5),'base']))
    print('Worst feasible result under any extension:',ex.iloc[0][['z2La','C','Hit2']].to_dict())
    # Independent direct check of all finite subsets. Solve both centres at each subset.
    for mask in range(2**len(names)):
        keep=[v for j,v in enumerate(names)if mask&(1<<j)]
        tab=t.loc[E+keep]
        sol=[solve(tab,h,r)for h in H]
        Z=np.array([o[0]for o in sol])
        s,st=stats(Z,x,y,i,j)
        if mask==2**len(names)-1:
            np.testing.assert_allclose(s,ref.structural_core,atol=1e-8)
            assert st[:3]==[0,6,0]
        cases.append([mask,len(keep),'|'.join(keep),sol[0][2],sol[1][2],*Z.ravel(),s[0]-sH[0],np.ptp(s),*st,max(o[-1]for o in sol)])
    a=table('subsets','mask n keep support1 support2 Al1 C1 La1 Al2 C2 La2 shift_first range correct tied reversed C Hit2 balance',cases)
    print('Subsets',len(a),'max La',a.La2.max(),'C range',a.C.min(),a.C.max(),'shifts',a.shift_first.min(),a.shift_first.max())
def main():
    register();bounds(*inputs())
if __name__=='__main__':main()
