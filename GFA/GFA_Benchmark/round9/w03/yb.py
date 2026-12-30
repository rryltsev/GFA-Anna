"""Structural sensitivity for Cu-Mg-Yb, chemical coordinates only. No update to the frozen benchmark."""
from round8.strict import P,prev,R,js,sha,write,lock,save,parse,top,win
from gfa_bench.phys_phases import _hull_calc,redistribute
from itertools import combinations
from datetime import datetime,timezone
import sys,numpy as np,pandas as pd
D=P('round9/w03');A=D/'phase';S='Cu-Mg-Yb';f=.15
modes=['partial','structural']
def register():
    lock()
    path=D/'yb_protocol.json';checksum=D/'yb_protocol.sha256'
    if '--register' in sys.argv:
        assert not path.exists() and not checksum.exists()
        inputs=[D/'yb.py',A/'ybcu_preprint.pdf',A/'den1_CuYb.png',A/'giv1.jpg',A/'ca4.jpg',A/'si2.png',
                A/'ic6b01315_si_001.cif',R/'phase_points.csv',R/'phase_scores.csv',R/'phase_centres.csv',
                R/'phase_search/amendments.csv',R/'predictions.csv',R/'observations.csv',
                *[prev/b/'models.json' for b in modes],P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py')]
        write(path,dict(utc=datetime.now(timezone.utc).isoformat(),
           design='Retrospective. 28 strict rods, same H centres and f=0.15, start with R8 combined. Enumerate both binary additions YbCu4.25 and YbCu4.4, and swap Cu5Yb for YbCu6.5. Compare 7 to 0 before other variants. Cross with both choices for tau3 and tau6 in partial, in structural cross instead with Mg0.01Cu0.99Yb replacing Mg0.02Cu0.98Yb per SI. 32 partial and 16 structural variants. Keep tau1 stoichiometric. No admission as a complete phase section, no composite registry update. Check material balance and verify active products by an independent exact support calculation. Report numerical sensitivity of ties.',
           sha256={p.as_posix():sha(p)for p in inputs}))
        checksum.write_text(sha(path),encoding='ascii')
    assert checksum.read_text()==sha(path)
    for p,h in js(path)['sha256'].items():assert sha(p)==h,p
def read(n):
    z=pd.read_csv(R/(n+'.csv'),float_precision='round_trip')
    return z[z.system==S].reset_index(drop=True)
def coords(s):
    p=parse(s);return [p.get(el,0.)/sum(p.values()) for el in S.split('-')]
def scenarios(reg,branch):
    for mask in range(32 if branch=='partial' else 16):
        v=reg.copy()
        def replace(a,b):
            assert b not in v.index
            if a:
                assert a in v.index
                v.drop(index=a,inplace=True)
            v.loc[b]=coords(b)
        if mask&1:replace('','YbCu4.25')
        if mask&2:replace('','YbCu4.4')
        if mask&4:replace('Cu5Yb','YbCu6.5')
        if branch=='partial':
            if mask&8:replace('Yb2Cu1.83Mg','Yb2Cu2Mg')
            if mask&16:replace('Yb9.034CuMg3.966','Yb2Cu0.2Mg0.8')
        elif mask&8:replace('Mg0.02Cu0.98Yb','Mg0.01Cu0.99Yb')
        a=v.values
        assert len(v)==len(np.unique(a.round(10),axis=0))==len(reg)+int(bool(mask&1))+int(bool(mask&2))
        assert np.max(abs(a.sum(1)-1))<1e-10 and a.min()>=0
        yield mask,v
def direct(h,a,r):
    """Check first-order global optimality over mixtures, without the hull or optimizer.
    At an interior solution, positive weights have equal minimal squared distance from x.
    Every mean product can be represented using at most three co-minimizing points.
    """
    q=r/np.mean(r);g=a**2@q
    for n in range(1,4):
        for ind in combinations(range(len(a)),n):
            y=a[list(ind)]
            if n==1:w=np.ones(1)
            else:
                diff=y[1:]-y[0]
                M=2*f*(diff*q)@diff.T
                if np.linalg.matrix_rank(M,tol=1e-14)<n-1:continue
                v=np.linalg.solve(M,2*(diff*q)@(h-f*y[0])-(1-f)*(g[list(ind[1:])]-g[ind[0]]))
                w=np.r_[1-v.sum(),v]
            if min(w)<-1e-10:continue
            product=w@y;x=(h-f*product)/(1-f)
            if min(x)<=1e-8:continue
            loss=(a-x)**2@q
            if max(loss[list(ind)])-min(loss)<1e-11:return x,product,list(ind),w
    raise AssertionError('no optimal support')
def main():
    register()
    obs=read('observations');ref=read('predictions').set_index('obs_id').loc[obs.obs_id]
    pts=read('phase_points');orig=read('phase_scores');cent=read('phase_centres')
    X=obs[['x1','x2','x3']].values;y=obs.low.values
    i,j=np.where(y[:,None]<y);best=y==y.max()
    assert (len(y),len(i),sum(best))==(28,310,1)
    def score(z):return -50*abs(X[:,None,:]-np.array(z)).sum(2).min(1)
    def rank(p):
        r=p[j]-p[i]
        return np.where(r>1e-9,1.,np.where(r< -1e-9,0.,.5))
    def stats(p):
        k=rank(p)
        assert abs(k.sum()-win(p,i,j))<1e-9
        return [k.mean(),top(p,2,best),sum(k==1),sum(k==.5),sum(k==0)]
    summary=[];checks=[];out=[];dif=[];locations=[]
    for branch in modes:
        m=js(prev/branch/'models.json')['core'][S]
        assert m['elements']==S.split('-')
        H=ref.H.to_numpy()
        np.testing.assert_allclose(score(m['centres']['H']),H,atol=1e-8,rtol=0)
        reg=pts[pts.branch==branch].set_index('formula')[['x1','x2','x3']]
        assert len(reg)==(17 if branch=='partial' else 20)
        baseline=orig[(orig.branch==branch)&(orig.scenario=='combined')].set_index('obs_id').loc[obs.obs_id].updated.values
        x0=cent[(cent.branch==branch)&(cent.scenario=='combined')].sort_values('centre')[['x1','x2','x3']].values
        for mask,v in scenarios(reg,branch):
            mod=dict(m,phases=v.values.tolist(),phase_names=v.index.tolist())
            _hull_calc(mod)
            base=[];analytic=[];err=[];dist=[]
            if mask in [0,7]:
                for formula,row in v.iterrows():locations.append([branch,mask,formula,*row])
            for k,h in enumerate(np.array(m['centres']['H'])):
                obj=redistribute(h,mod['radii'],mod['planes'],f=f)
                assert obj['status']=='ok' and obj['residual']<1e-7
                x=np.array(obj['at_frac']);b=np.array(obj['products'])
                e=max(abs(.85*x+.15*b-h))
                assert min(x.min(),b.min())>=-1e-7 and e<1e-8
                z,p,idx,w=direct(h,v.values,np.array(m['radii']))
                assert max(abs(.85*z+.15*p-h))<1e-12
                drift=50*abs(x-x0[k]).sum()
                error=max(abs(z-x))
                support=' | '.join(f'{v.index[l]} {val:.10f}' for l,val in zip(idx,w))
                checks.append([branch,mask,k+1,*h,*x,*b,e,*z,error,drift,support])
                base.append(x);analytic.append(z);err.append(error);dist.append(drift)
            q=score(base);a=score(analytic)
            if not mask:np.testing.assert_allclose(q,baseline,rtol=0,atol=1e-8)
            if mask==(24 if branch=='partial' else 0) and branch=='partial':
                np.testing.assert_allclose(q,ref.partial_core,rtol=0,atol=1e-8)
            for k,row in obs.iterrows():out.append([branch,mask,row.obs_id,row.formula,y[k],H[k],q[k],a[k]])
            delta=rank(q)-rank(baseline);change=rank(q)-rank(a)
            for n in np.flatnonzero((delta!=0)|(change!=0)):
                dif.append([branch,mask,obs.iloc[i[n]].formula,obs.iloc[j[n]].formula,rank(baseline)[n],rank(q)[n],rank(a)[n]])
            summary.append([branch,mask,len(v)-3,*stats(H)[:2],*stats(q),*stats(a)[:2],sum(delta>0),sum(delta<0),sum(change!=0),max(dist),max(err),max(abs(q-baseline))])
    for title,rows,keys in [('yb_summary',summary,'branch mask count C_H Hit2_H C Hit2 correct ties wrong exact_C exact_Hit2 improved worsened pair_disagreement shift solver_diff max_score_change'),
      ('yb_centres',checks,'branch mask k hCu hMg hYb xCu xMg xYb pCu pMg pYb balance directCu directMg directYb max_error shift products'),
      ('yb_scores',out,'branch mask id formula Dmm H H15 direct'),
      ('yb_diffs',dif,'branch mask smaller larger combined H15 direct'),
      ('yb_locations',locations,'branch mask formula Cu Mg Yb')]:
        df=pd.DataFrame(rows,columns=keys.split());save(df,D/(title+'.csv'))
        if title=='yb_summary':
            print(df[df['mask'].isin([0,7,24,31])].to_string(index=False))
            print('numeric',df.pair_disagreement.sum(),df.solver_diff.max())
            df.columns=['Ветвь','Маска','Координат без элементов','C H','Hit@2 H','C H15','Hit@2 H15','Верно','Равные','Неверно','C проверка','Hit@2 проверка','Улучшено','Ухудшено','Расхождений с проверкой','Сдвиг центра, ат.%','Погрешность, доля','Изменение оценки']
            df.to_csv(D/'H15_Cu-Mg-Yb.csv',encoding='utf-8-sig',decimal=',',sep=';',index=False,float_format='%.12g')
if __name__=='__main__':main()
