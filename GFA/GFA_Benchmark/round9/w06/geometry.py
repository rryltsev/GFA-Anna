"""A-priori sensitivity and a one-anchor certificate. No inferred phase is added to experimental files."""
from round8.strict import P,R,prev,js,sha,write,save,lock,parse,top,win
from round9.w03.yb import direct
from round9.w04.geometry import bound
from gfa_bench.phys_phases import _hull_calc,redistribute
from datetime import datetime,timezone
from itertools import product
import pandas as pd,numpy as np,sys
D=P('round9/w06');A=D/'phase';S='Mg-Yb-Zn';f=.15
def register():
    lock();p=D/'protocol.json';c=D/'protocol.sha256'
    if '--register' in sys.argv:
        assert not p.exists()and not c.exists()
        files=[D/'geometry.py',A/'amendments.csv',A/'kur18s3si_p3.png',A/'kur18s3si_p5.png',A/'ybzn_source.png',prev/'partial/models.json',
               P('round9/w03/yb.py'),P('round9/w04/geometry.py'),P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py'),
               *[R/n for n in ['observations.csv','predictions.csv','phase_points.csv','phase_scores.csv','phase_centres.csv']]]
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),design='Retrospective, H fixed, f=0.15, Mg-Yb-Zn, R8 partial. Test Mg29Zn60Yb11 as alternative to Mg29Zn61Yb10 with and without Mg75Zn7Yb18. All single omissions from combined, pure vertices only and with YbZn only. Determine if the retained 1:1 binary phase alone suffices to certify a stable top prediction for the 16 patent examples regardless of other phases. Derive a conservative C envelope from the nearest phase inequality; partition Mg and Yb thresholds. Test attainability of bounds with all single hypothetical coordinates at 0.5 at.% intervals, with the R8 combined registry, labelled as theoretical only. No choices of physical phase coordinates based on accuracy. No claim of complete isotherm.',sha256={x.as_posix():sha(x)for x in files}))
        c.write_text(sha(p),encoding='ascii')
    assert c.read_text()==sha(p)
    for file,v in js(p)['sha256'].items():assert sha(file)==v,file
def table(name,rows,cols):
    df=pd.DataFrame(rows,columns=cols.split())
    p=D/(name+'.csv')
    if '--register'in sys.argv:save(df,p)
    pd.testing.assert_frame_equal(df,pd.read_csv(p,keep_default_na=False,float_precision='round_trip'),check_dtype=False,atol=1e-10,rtol=0)
    return df
def read(n):return pd.read_csv(R/(n+'.csv'),float_precision='round_trip').query('system==@S').reset_index(drop=True)
def inputs():
    m=js(prev/'partial/models.json')['core'][S];assert m['elements']==S.split('-')
    d=read('observations');ref=read('predictions').set_index('obs_id').loc[d.obs_id]
    X=d[['x1','x2','x3']].values;y=d.low.values
    assert len(y)==16 and set(y)=={1.,2.} and sum(y==2)==3 and d.source.unique().tolist()==['CN101736209B']
    pts=read('phase_points').set_index('formula')[['x1','x2','x3']]
    assert len(pts)==17 and pts.index.is_unique
    a,b='Mg29Zn61Yb10','Mg29Zn60Yb11';g='Mg75Zn7Yb18'
    row=pd.read_csv(A/'amendments.csv').iloc[0]
    assert row.system==S and row.formula==b and row.replace_formula==a
    reduced=pts.drop(index=g)
    assert set(reduced.index)==set(m['phase_names'])
    np.testing.assert_allclose(reduced.loc[m['phase_names']],m['phases'],atol=1e-12,rtol=0)
    new=pts.drop(index=a);new.loc[b]=np.array([parse(b)[k]for k in S.split('-')])/100
    return m,d,ref,X,y,pts,new
def curve(z,X):return -50*abs(X[:,None,:]-np.array(z)[None,:,:]).sum(2).min(1)
def stats(s,y):
    i,j=np.where(y[:,None]<y);e=s[j]-s[i];best=y==y.max()
    assert len(i)==39
    return [sum(e>1e-9),sum(abs(e)<=1e-9),sum(e< -1e-9),win(s,i,j)/len(i),top(s,2,best)]
def solve(h,tab,m):
    a=tab.to_numpy(float);r=np.array(m['radii']);q=r/r.mean()
    assert np.max(abs(a.sum(1)-1))<1e-10 and a.min()>=0
    if len(a)>3:
        model=dict(m,phases=a.tolist(),phase_names=list(tab.index));_hull_calc(model)
        u=redistribute(h,r,model['planes'],f=f)
        assert u['status']=='ok'
        approx=np.array(u['at_frac'])
        order=np.argsort((a-approx)**2@q)
    else:order=np.arange(3)
    z,p,idx,w=direct(h,a[order],r)
    if len(a)==3:
        # Zero mixing enthalpy at each pure vertex. A constant-zero supporting plane.
        u=redistribute(h,r,[[q[0]-q[2],q[1]-q[2],q[2]]],f=f);assert u['status']=='ok'
        approx=np.array(u['at_frac'])
    delta=abs(approx-z).max();res=abs(h-(1-f)*z-f*p).max()
    loss=(a-z)**2@q
    assert max(loss[order[idx]])-min(loss)<1e-10 and delta<1e-7 and res<1e-11
    assert min(z)>0 and min(p)>-1e-10 and min(w)>-1e-10
    return z,[*h,*z,*p,','.join(tab.index[order[idx]]),','.join('%.12g'%v for v in w),min(loss),delta,res]
def scenarios(m,d,ref,X,y,pts,new):
    hs=np.array(m['centres']['H']);g='Mg75Zn7Yb18'
    rows=[];cs=[];scores=[]
    baseline=curve(hs,X)
    np.testing.assert_allclose(baseline,ref.H.to_numpy(),atol=1e-8,rtol=0)
    matrices={'R7':pts.drop(index=g),'R8':pts,'K18_noMg75':new.drop(index=g),'K18':new,'vertices':pts.iloc[:3],'anchor':pts.loc[['Mg','Yb','Zn','YbZn']]}
    matrices.update({'omit_'+n:pts.drop(index=n)for n in pts.index[3:]})
    rows.append(['H',0,*stats(baseline,y),d.formula.iat[baseline.argmax()],0.])
    for k,b in matrices.items():
        allz=[]
        for i,h in enumerate(hs,1):
            z,aux=solve(h,b,m)
            cs.append([k,i,*aux]);allz.append(z)
        s=curve(allz,X)
        if k=='R7':np.testing.assert_allclose(s,ref.partial_core.values,atol=1e-7,rtol=0)
        if k=='R8':
            u=read('phase_scores').query('scenario=="combined"').set_index('obs_id').loc[d.obs_id]
            np.testing.assert_allclose(s,u.updated.values,atol=1e-7,rtol=0)
        rows.append([k,len(b)-3,*stats(s,y),d.formula.iat[s.argmax()],abs(s-ref.partial_core.values).max()])
        for o,v in zip(d.obs_id,s):scores.append([k,o,v])
    table('centres',cs,'case centre h_Mg h_Yb h_Zn z_Mg z_Yb z_Zn p_Mg p_Yb p_Zn support weights minimum approx_error balance')
    out=table('scenarios',rows,'case phases wins ties loss C Hit2 first max_delta_partial')
    table('scores',scores,'case obs_id H15')
    print(out.iloc[:7].round(6).to_string(index=False))
def analytic(m,d,X,y,pts):
    hs=np.array(m['centres']['H']);r=np.array(m['radii']);q=r/r.mean()
    anchor=pts.loc['YbZn'].to_numpy(float)
    assert np.allclose(anchor,[0,.5,.5])
    bounds=[];rows=[];jensen=[]
    k=q+1/((1/q).sum()-1/q)
    for n,h in enumerate(hs,1):
        U,_,_,lo,hi=bound(h,r)
        assert lo.min()>0
        jensen.append(lo)
        # All nonzero product weights are at equal minimum squared distance to z.
        # Jensen gives ||h-z||^2 <= f^2 ||anchor-z||^2. Complete the square.
        mu=(h-f*f*anchor)/(1-f*f);radius=f/(1-f*f)*np.sqrt((anchor-h)**2@q)
        a=np.maximum.reduce([lo,mu-radius/np.sqrt(k),(h-f)/(1-f)])
        b=np.minimum.reduce([hi,mu+radius/np.sqrt(k),h/(1-f)])
        bounds.append([a,b])
        for i,e in enumerate(S.split('-')):
            rows.append([n,e,h[i],q[i],k[i],lo[i],hi[i],anchor[i],mu[i],radius,a[i],b[i]])
    limits=table('limits',rows,'centre el h q k Jensen_min Jensen_max anchor mu radius lower upper')
    (l1,u1),(l2,u2)=bounds
    # Exact simplification 50*L1(X-z) = 100*L_inf(X-z) for two compositions with three elements.
    low=100*np.maximum(l1-X,X-u1).max(1).clip(0);high=100*np.maximum(u2-X,X-l2).max(1)
    sep=low-high
    assert min(sep)>0
    assert min(l2[2]-X[:,2])>0
    assert l2[0]>.096 and u2[0]<.135 and l2[1]>.489 and u2[1]<.531 and u2[2]<.395
    assert set(d.formula[y==2])=={'Yb67Zn20Mg13','Yb62.5Zn20Mg17.5','Yb60Zn22.5Mg17.5'}
    # A,B,C order in the report. Effective scores use Zn minus positive Mg,Yb deficits.
    part=[]
    best='Yb60Zn22.5Mg17.5'
    for name,x,yy,p,h,g in zip(d.formula,X,y,low,high,sep):
        maxs=x[2]-np.maximum(l2[:2]-x[:2],0).sum()
        mins=x[2]-np.maximum(u2[:2]-x[:2],0).sum()
        if name==best:assert abs(maxs-.225)<1e-10 and abs(mins-maxs)<1e-10
        else:assert maxs<.225-1e-5
        part.append([name,yy,p,h,g,100*mins,100*maxs,100*(.225-maxs)])
    tab=table('distance',part,'formula Dmax first_min second_max separation eff_min eff_max gap_vs_winner')
    # Continuous signs. Breakpoints in m at .100,.110,.120,.130.
    # y needs only .50 and .50+positive_part(m-.13).
    bins=np.array([.096,.100,.105,.110,.120,.130,.135])
    def probes(x):return sorted(set([*x,*((x[1:]+x[:-1])/2)]))
    partition=[]
    for mg in probes(bins):
        for yb in probes(np.unique([.489,.5,.5+max(0.,mg-.13),.531])):
            # Conservative outer cover from Zn < .395. Discard only the full impossible rectangle.
            if mg<=.105 and yb<=.5:continue
            z=np.array([mg,yb,1-mg-yb])
            eff=X[:,2]-np.maximum(z[:2]-X[:,:2],0.).sum(1)
            s=100*(eff-z[2])
            np.testing.assert_allclose(curve([z],X),s,atol=1e-10,rtol=0)
            assert d.formula.iat[s.argmax()]==best
            partition.append([mg,yb,*stats(s,y)])
    a=table('partition',partition,'Mg_probe Yb_probe wins ties loss C Hit2')
    print(limits[['centre','el','lower','upper']].round(6).to_string(index=False))
    print('distance margin',min(sep),'first choice gap',tab[tab.formula!=best].gap_vs_winner.min(),'cells',len(a),'C bounds',a.C.min(),a.C.max())
    return a
def attain(m,d,X,y,pts,partition):
    # Not observations. Uniform scan of hypothetical coordinates, with a geometric feasibility test.
    h=np.array(m['centres']['H'][1]);r=np.array(m['radii']);q=r/r.mean()
    v=pts.to_numpy();grid=np.array([(a,b,200-a-b)for a in range(201)for b in range(201-a)])/200
    z=(h-f*grid)/(1-f);eligible=np.flatnonzero(z.min(1)>0)
    margin=np.min(((v[None,:,:]-z[eligible,None,:])**2)@q,axis=1)-((grid[eligible]-z[eligible])**2)@q
    ids=eligible[margin>=1.e-9];zs=z[ids]
    assert len(ids)>0
    s=-50*abs(zs[:,None,:]-X[None,:,:]).sum(2)
    i,j=np.where(y[:,None]<y)
    e=s[:,j]-s[:,i]
    C=((e>1e-9).sum(1)+.5*(abs(e)<=1e-9).sum(1))/len(i)
    assert min(C)>=partition.C.min()-1e-12 and max(C)<=partition.C.max()+1e-12
    result=[];detail=[]
    for ck,num in zip(*np.unique(C,return_counts=True)):
        result.append([len(grid),len(ids),ck,num])
    table('theoretical_grid',result,'grid strict_support C count')
    for desc,cv in [('lower',min(C)),('upper',max(C))]:
        pos=int(np.where(C==cv)[0][0]);a=grid[ids[pos]];test=pts.copy();test.loc['synthetic_only']=a
        sol=[solve(hh,test,m)[0] for hh in np.array(m['centres']['H'])]
        score=curve(sol,X)
        np.testing.assert_allclose(sol[1],zs[pos],rtol=0,atol=1e-9)
        np.testing.assert_allclose(score,s[pos],rtol=0,atol=1e-8)
        assert abs(stats(score,y)[3]-cv)<1e-12
        detail.append([desc,'theoretical only',*a,*sol[1],*stats(score,y),d.formula.iat[score.argmax()]])
    print(table('theoretical_examples',detail,'end status Mg Yb Zn z_Mg z_Yb z_Zn wins ties loss C Hit2 first').round(6).to_string(index=False))
def main():
    register();m,d,ref,X,y,pts,new=inputs()
    scenarios(m,d,ref,X,y,pts,new)
    cp=analytic(m,d,X,y,pts)
    attain(m,d,X,y,pts,cp)
if __name__=='__main__':main()
