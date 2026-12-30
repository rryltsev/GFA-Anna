"""Secondary, post hoc diagnostics. No fit, phase re-selection or Dmax reassignment."""
from round7.export import *
from gfa_bench.phys_phases import redistribute
from scipy.optimize import linprog

def concord(g,y):
    i,j=pairs(g)
    z=np.asarray(y)[j]-np.asarray(y)[i]
    return np.where(z>1e-9,1.,np.where(z< -1e-9,0.,.5)).mean()

def checks():
    d=read();verify()
    p=tab('predictions').set_index('obs_id')
    u=tab('h15/predictions').query("mode=='core'").set_index('obs_id')
    x=tab('structural/predictions').query("mode=='core'").set_index('obs_id')
    t=d[d.basis=='Table1'].copy().join(p[['W','negP','H']],on='obs_id')
    t['H15']=t.obs_id.map(pd.concat([u.H15,x.H15]))
    assert len(t)==27 and t.H15.notna().all()
    t['dTx']=t.Tx-t.Tg;t['Trg']=t.Tg/t.Tl;t['gamma']=t.Tx/(t.Tg+t.Tl)
    rows=[]
    for s,g in t.groupby('system'):
        rows.append(dict(system=s,points=len(g),pairs=len(pairs(g)[0]),**{name:concord(g,g[name]) for name in
          ['W','negP','H','H15','Tg','dTx','delta_printed','Trg','gamma']}))
    save(rows,R/'thermal_diagnostic.csv')
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    tests=[]
    for test,q in variants7(d).items():
        for s,g in q[q.system.isin(u.system.unique())].groupby('system'):
            z=u.loc[g.obs_id]
            a,b=concord(g,z.H),concord(g,z.H15)
            tests.append(dict(subset=test,system=s,n=len(g),pairs=len(pairs(g)[0]),H=a,H15=b,delta=b-a))
    v=pd.DataFrame(tests);save(v,R/'phase_stress.csv')
    print(v.groupby('subset')[['H','H15','delta']].mean().round(5).to_string())
    assert v[v.subset=='target'].pairs.sum()==311
    # The same geometric 15% correction at measured compositions instead of model centres.
    # A compatible phase representation need not be unique. No physical onset is assumed.
    phase_diags=[]
    for f,stage,seen in [('La60Al30C10','annealed_800K_600s',['AlLa3','Al11La3','LaC2','La','Al2La']),
         ('Co64Mo22B14','TEM_traces',['Co23B6','Co2Mo3']),('Co56W28B16','Fig4_caption',['WCoB']),
         ('Co63W21B16','Fig4_text',['WCoB'])]:
        g=t[t.formula==f].iloc[0];s=g.system
        X=g[['x1','x2','x3']].to_numpy(dtype=float)
        for mode in ['core','extended']:
            m=js(R/('structural' if s==LA else 'h15')/'models.json')[mode][s]
            r=redistribute(X,m['radii'],m['planes'],.15)
            assert r['status']=='ok' and r['residual']<1.e-7
            y=np.array(m['phases']);q=np.array(m['radii']);q=q/q.mean()
            sol=linprog((y*y)@q,A_eq=y.T,b_eq=r['products'],method='highs-ds')
            assert sol.success
            err=abs(X-.15*(sol.x@y)-.85*np.array(r['at_frac'])).max()
            assert err<1e-7
            prod={k:w for k,w in zip(m['phase_names'],sol.x) if w>1e-7}
            phase_diags.append(dict(system=s,formula=f,condition=stage,mode=mode,observed=' '.join(seen),
                in_inventory=' '.join(sorted(set(seen)&set(m['phase_names']))),products=' | '.join(f'{k}={v:.6f}' for k,v in prod.items()),
                same_formula=' '.join(sorted(set(seen)&set(prod))),balance_error=err))
    save(phase_diags,R/'phase_products.csv')
    print(pd.DataFrame(phase_diags)[['formula','mode','products','same_formula']].to_string(index=False))
    nb=d[d.system==NB].copy()
    nb.low-=.1;nb.high+=.1
    assert len(pairs(nb)[0])==6
if __name__=='__main__':checks()
