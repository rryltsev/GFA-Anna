"""Check three phase branches from their raw predictions using the independent pair routine."""
import numpy as np
from round5.cohort import *
from round4.audit.recheck import system as recompute

def main():
    check('phase_inputs')
    d=read();d=d[d.tier!='sensitivity'].set_index('obs_id');design=check('design')
    pairs0=tab('phase_pairs')
    checks=[]
    def compare(k,lhs,rhs):
        a=np.asarray(lhs,dtype=float);b=np.asarray(rhs,dtype=float)
        assert a.shape==b.shape and np.allclose(a,b,equal_nan=True,atol=1e-10,rtol=0), (k,a,b)
        checks.append(dict(field=k,count=a.size))
    for folder in ['h15','structural','partial']:
        pred=tab(folder+'/predictions');z=tab(folder+'/series')
        summary=tab(folder+'/summary');paired=tab(folder+'/paired')
        source=tab(folder+'/balances')
        assert source.status.isin(['ok','boundary']).all()
        assert source[['balance_error','objective_error','max_violation']].max().max()<1e-7
        for field in ['start_at','products_at','residual_at']:
            source[field]=source[field].str.split('/').apply(lambda a:np.array(list(map(float,a))))
        for row in source.itertuples():
            compare('mass_balance',row.start_at,(1-row.f)*row.residual_at+row.f*row.products_at)
            if row.method=='H15':assert row.f==.15
        for (mode,s),q in pred.groupby(['mode','system']):
            g=d.loc[q.obs_id].reset_index()
            assert len(g)==(d.system==s).sum() and set(g.system)=={s}
            for method in ['H','H15','HE','HE15','W','W10','C0peaks','entropy','negP']:
                a=z[(z.system==s)&(z['mode']==mode)&(z.method==method)]
                if not np.isfinite(q[method]).all():
                    assert a.empty
                    continue
                g[method]=q[method].values
                r=recompute(g,method,mode,[])
                assert len(a)==1
                for k in ['n','pairs','leaders','correct','C','hit1','hit2','hit2_lower','hit2_upper','rand2']:
                    compare(k,r[k],a.iloc[0][k])
                if method in ['H','H15']:
                    j=pairs0[(pairs0.folder==folder)&(pairs0['mode']==mode)&(pairs0.system==s)]
                    assert len(j)==r['pairs']
                    compare('pair_sum',j[method.lower()].sum(),r['correct'])
        for a in summary[summary.method.isin(['H','H15'])].itertuples():
            mo,k=a.subset.split('_')
            x=z[(z['mode']==mo)&(z.method==a.method)]
            if k!='both':x=x[x.system.isin(design[k])]
            compare('summary',[x.C.mean(),x.hit2.mean(),len(x),x.n.sum(),x.pairs.sum()],[a.C,a.hit2,a.systems,a.rows,a.pairs])
        for a in paired[(paired.left=='H15')&(paired.right=='H')&(paired.metric=='C')].itertuples():
            mo,k=a.subset.split('_')
            x=z[z['mode']==mo]
            if k!='both':x=x[x.system.isin(design[k])]
            w=x.pivot(index=['system','origin'],columns='method',values='C')
            diff=w.H15-w.H
            if a.block=='publication':diff=diff.groupby(level='origin').mean()
            v=diff.values;lo,hi=np.quantile(np.random.default_rng(20261228).choice(v,(10000,len(v))).mean(axis=1),[.025,.975])
            compare('paired',[len(v),v.mean(),lo,hi],[a.n,a.delta,a.low,a.high])
    e=tab('h15/endpoints')
    for s,n in [(LA,16),(ND,4)]:
        q=e[(e.method=='H15')&(e.system==s)]
        assert len(q)==n and q.coordinates.nunique()==n and q.C.nunique()==1
    final=pd.DataFrame(checks).groupby('field',as_index=False)['count'].sum()
    print('Phase checks',final['count'].sum())
    save(final,R/'phase_audit.csv')
if __name__=='__main__':main()

