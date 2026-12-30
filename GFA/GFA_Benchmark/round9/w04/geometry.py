"""Sufficient, chemistry-independent ordering test for fixed H centres, not a phase-equilibrium model."""
from round8.strict import P,R,prev,js,sha,write,save,lock,parse,top,win
from round9.w03.yb import direct
from gfa_bench.phys_phases import _hull_calc,redistribute
import sys,numpy as np,pandas as pd
from datetime import datetime,timezone
D=P('round9/w04');A=D/'phase'
f=.15; branches=('h15','structural','partial')
focus=('Ag-Mg-Yb','Mg-Pd-Yb')
def register():
    lock();j=D/'plan.json';c=D/'plan.sha256'
    if '--register' in sys.argv:
        assert not j.exists() and not c.exists()
        files=[D/'geometry.py',D/'pt/9138.json',P('round9/w03/yb.py'),R/'phase_test.py',P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py'),
          *[A/n for n in ('scenarios.csv','ag26.pdf','makReport.pdf','MPI09.pdf','AG-MG.html','MG-PD.html','codm1509576.cif','codm1536953.cif','AgMgCOD.csv')],
          *[R/n for n in ('predictions.csv','observations.csv','phase_points.csv','phase_scores.csv')],*[prev/b/'models.json'for b in branches]]
        write(j,dict(utc=datetime.now(timezone.utc).isoformat(),design='Retrospective. At f=.15 derive a sufficient geometric test for constant pair ordering for any extension/replacement of phase points retaining pure elements, fixed two H centres, quadratic redistribution and L1 scores. Check all nine systems of R8, structural branch where available. For Ag-Mg-Yb and Mg-Pd-Yb cross-check with independent support calculation, original registry, R8 combined, pure elements, and every separate scenario in phase/scenarios.csv applied to R8 combined. No selection using concordance or Dmax. Theoretical bounds on f are descriptive only. No new full sections.',
          sha256={p.as_posix():sha(p)for p in files}))
        c.write_text(sha(j),encoding='ascii')
    assert c.read_text()==sha(j)
    for p,v in js(j)['sha256'].items():assert sha(p)==v,p
def read(n):return pd.read_csv(R/(n+'.csv'),float_precision='round_trip')
def coord(s,els):
    a=parse(s);assert not set(a)-set(els)
    return np.array([a.get(e,0)for e in els])/sum(a.values())
def branches_for(s):
    return 'h15' if s=='B-Co-W' else 'partial' if s=='Mg-Yb-Zn' else 'structural'
def entries(m,s,updates):
    cols=['x1','x2','x3'];els=m['elements']
    reg=pd.DataFrame(m['phases'],index=m['phase_names'],columns=cols)
    yield 'R7',reg
    if s=='Ag-Mg-Yb':
        tab=read('phase_points')
        reg=tab.loc[(tab.system==s)&(tab.branch=='structural')].set_index('formula')[cols]
    yield 'R8',reg
    yield 'elements',reg.loc[els]
    for name,rows in updates[updates.system==s].groupby('scenario'):
        u=reg.copy()
        for a in rows.itertuples():
            if a.replace_formula:
                assert a.replace_formula in u.index
                u.drop(index=a.replace_formula,inplace=True)
            assert a.formula not in u.index
            u.loc[a.formula]=coord(a.formula,els)
        yield name,u
def bound(h,r):
    # upper bound from z=h, mean product h formed by pure vertices.
    # any feasible solution has loss >= (1-f)/f^2 ||z-h||^2 by Jensen.
    q=r/r.mean();U=(h*(1-h))@q
    k=q+1/(np.sum(1/q)-1/q)
    assert min(k)>0 and U>0
    delta=f*np.sqrt(U/((1-f)*k))
    lo=np.maximum.reduce([h-delta,(h-f)/(1-f),np.zeros(3)])
    hi=np.minimum.reduce([h+delta,h/(1-f),np.ones(3)])
    assert (lo<=h).all() and (hi>=h).all()
    return U,k,delta,lo,hi
def main():
    register()
    obs=read('observations');ref=read('predictions').set_index('obs_id')
    updates=pd.read_csv(A/'scenarios.csv',keep_default_na=False)
    assert set(updates.system)==set(focus)
    models={b:js(prev/b/'models.json')['core'] for b in branches}
    results=[];proof=[];bounds=[];checks=[];detail=[];pair_table=[]
    for s,d in obs.groupby('system'):
        d=d.reset_index(drop=True);b=branches_for(s);m=models[b][s];els=s.split('-')
        assert m['elements']==els and set(els)<=set(m['phase_names'])
        x=d[['x1','x2','x3']].values
        H=np.asarray(m['centres']['H']);r=np.asarray(m['radii']);q=r/r.mean()
        assert H.shape==(2,3) and r.min()>0
        np.testing.assert_allclose(H.sum(1),1,atol=1e-10,rtol=0)
        np.testing.assert_allclose(x.sum(1),1,atol=1e-10,rtol=0)
        boundlist=[bound(h,r)for h in H]
        for j,(U,k,delta,lo,hi)in enumerate(boundlist):
            for t,el in enumerate(els):bounds.append([s,b,j+1,el,H[j,t],q[t],U,k[t],delta[t],lo[t],hi[t],min(x[:,t]),max(x[:,t])])
        # Require both other fractions to fall strictly below every shifted centre.
        L=np.min([v[3]for v in boundlist],axis=0);gap=L-x.max(axis=0)
        ok=np.flatnonzero(gap>1e-9)
        unique=next(iter(set(range(3))-set(ok))) if len(ok)==2 else None
        y=d.low.values;i,j=np.where(y[:,None]<y);best=y==y.max()
        def score(z):return -50*abs(x[:,None,:]-np.asarray(z)).sum(2).min(1)
        def rank(p):
            diff=p[j]-p[i]
            return np.where(diff>1e-9,1.,np.where(diff< -1e-9,0.,.5))
        def stats(p):
            a=rank(p);assert abs(a.sum()-win(p,i,j))<1e-9
            return [a.mean(),top(p,2,best),sum(a==1),sum(a==.5),sum(a==0)]
        p=score(H);v=ref.loc[d.obs_id];test=v[b+'_core'].values
        np.testing.assert_allclose(v.H,p,rtol=0,atol=1e-8)
        if unique is not None:
            z=-100*x[:,unique];limit=[]
            for l,h in enumerate(H):
                U,k=boundlist[l][:2]
                for a in ok:
                    t=max(x[:,a]);w=h[a]-t
                    assert w>0
                    limit.append(max(w/(1-t),2*w/(w+np.sqrt(w*w+4*U/k[a]))))
            assert min(limit)>f
            for v0 in [p,test]:
                assert np.ptp(z-v0)<1e-7 and (rank(z)==rank(v0)).all()
                assert stats(v0)==stats(z)
            for l in range(len(i)):pair_table.append([s,d.formula[i[l]],d.formula[j[l]],rank(z)[l],rank(p)[l],rank(test)[l]])
            proof.append([s,len(d),len(i),els[unique],100*min(gap[ok]),min(limit),*stats(z)])
        else:proof.append([s,len(d),len(i),'','','','','','','',''])
        if s not in focus:continue
        assert unique is not None
        for name,reg in entries(m,s,updates):
            a=reg.values
            assert len(a)==len(np.unique(a.round(10),axis=0))
            assert min(a.flatten())>=0 and abs(a.sum(1)-1).max()<1e-10
            np.testing.assert_allclose(reg.loc[els].values,np.eye(3),rtol=0,atol=1e-12)
            mod=dict(m,phases=a.tolist(),phase_names=reg.index.tolist())
            if name=='elements':
                mod['planes']=[[q[0]-q[2],q[1]-q[2],q[2]]]
            else:_hull_calc(mod)
            centres=[];analytic=[];errors=[];residuals=[]
            for l,h in enumerate(H):
                sol=redistribute(h,r,mod['planes'],f=f)
                assert sol['status']=='ok'
                zz=np.array(sol['at_frac']);u=np.array(sol['products'])
                za,ua,k,w=direct(h,a,r)
                e=np.max(abs(zz-za))
                bal=max(abs((1-f)*zz+f*u-h))
                assert bal<1e-8 and e<1e-8 and min(u)>-1e-8 and zz.min()>0
                U,_,_,lo,hi=boundlist[l]
                assert (lo<=zz+1e-9).all() and (hi>=zz-1e-9).all()
                jensen=(1-f)/f**2*((zz-h)**2@q)
                assert jensen<=sol['score']+1e-8 and sol['score']<=U+1e-8
                support=' | '.join(f'{reg.index[n]} {v1:.10f}'for n,v1 in zip(k,w))
                checks.append([s,name,l+1,*h,*zz,*u,*za,e,bal,jensen,sol['score'],U,support])
                centres.append(zz);analytic.append(za);errors.append(e);residuals.append(bal)
            out=score(centres);alt=score(analytic)
            if name=='R7':np.testing.assert_allclose(test,out,rtol=0,atol=1e-8)
            if name=='R8':
                base=out
                if s=='Ag-Mg-Yb':
                    a0=read('phase_scores')
                    q0=a0[(a0.system==s)&(a0.scenario=='combined')].set_index('obs_id').loc[d.obs_id].updated.values
                    np.testing.assert_allclose(out,q0,rtol=0,atol=1e-8)
                else:np.testing.assert_allclose(test,out,rtol=0,atol=1e-8)
            for w0 in (out,alt):
                assert np.ptp(w0-z)<1e-7 and (rank(w0)==rank(z)).all() and stats(w0)==stats(z)
            for k0,row in d.iterrows():detail.append([s,name,row.obs_id,row.formula,y[k0],z[k0],p[k0],out[k0],alt[k0]])
            results.append([s,name,len(reg)-3,len(i),*stats(out),max(errors),max(residuals),np.ptp(out-z),np.mean(out-(test if name=='R7' else base))])
    for key,v,fields in [('limits',bounds,'system branch centre element h q U k delta lo hi xmin xmax'),
           ('test',proof,'system n pairs element margin_atpct f_open C Hit2 correct equal wrong'),
           ('summary',results,'system scenario n_phases pairs C Hit2 correct equal wrong error balance spread shift_vs_R8'),
           ('scores',detail,'system scenario id formula Dmm minusMg H H15 direct'),
           ('pairs',pair_table,'system smaller larger shortcut H H15'),
           ('centres',checks,'system scenario centre h1 h2 h3 z1 z2 z3 p1 p2 p3 direct1 direct2 direct3 error balance lower loss upper support')]:
        df=pd.DataFrame(v,columns=fields.split())
        if key=='summary':
            for sys0 in df.system.unique():
                df.loc[(df.scenario=='R7')&(df.system==sys0),'shift_vs_R8']=-float(np.mean(np.array([u[7]for u in detail if u[:2]==[sys0,'R8']])-np.array([u[7]for u in detail if u[:2]==[sys0,'R7']])))
            print('scenario checks',len(df),df.pairs.sum(),df.error.max(),df.balance.max())
        save(df,D/('mg_'+key+'.csv'))
        if key=='test':
            print(df.to_string(index=False))
            df.columns=['Система','Составов','Пар','Сортировка по возрастанию','Запас ат.%','Доказано при f меньше','C','Hit@2','Верно','Равных','Ошибок']
            df.to_csv(D/'Границы_H15.csv',sep=';',decimal=',',index=False,encoding='utf-8-sig')
if __name__=='__main__':main()
