"""System-level paired comparisons after the lock. ML is always restricted to the primary cohort."""
from round7.cohort import *
from round4.score import KEYS,grid,summary_stats
from gfa_bench.metrics import evaluate_series,take
from gfa_bench.phys_grid import _leaders

def variants7(d):
    t=d[d.target_group]
    mo=t.formula=='Co64Mo22B14'
    w=t.formula.isin(['Co63W21B16','Co56W28B16'])
    m6=t.formula=='Mg69Ni15La16'
    strict=(t.system!=LA)|(t.basis=='Table1')
    msk=((t.system!=MO)|((t.x3>=.18)&(t.x3<=.28)&(t.x1>=.11)&(t.x1<=.17))) & ((t.system!=TW)|((t.x3>=.15)&(t.x3<=.30)&(t.x1>=.11)&(t.x1<=.19)))
    assert (~msk).sum()==8
    full=d.copy()
    full.loc[d.system==LA,'high']=d.loc[d.system==LA,'low']
    full.loc[d.system==LA,'Dmm']=d.loc[d.system==LA,'low'].astype(int).astype(str)
    assert len(pairs(full[full.system==LA])[0])==161
    ret={'target':t,'kept14':t[t.system!=LA],'map':full,'LaT1':t[strict],
        'no_Mg6':t[~m6],'T1_rod':t[strict&~m6],'no_MoTEM':t[~mo],
        'no_WFig4':t[~w],'no_both':t[~mo&~w],'ranges':t[msk],
        'strict_checks':t[msk&~mo&~w&~m6&strict],
        'only_articles':t[~t.originating_doi.str.lower().str.startswith(('us','cn'))],
        'no_supersets':t[~t.previous_RF_superset],'no_YbZn':t[t.system!='Mg-Yb-Zn'],
        'no_bounds_in_original':t.groupby('system').filter(lambda g:(g.low==g.high).all()),
        'ten_or_more':t.groupby('system').filter(lambda g:len(g)>=10)}
    exact=t[t.low==t.high]
    ret['exact_retest']=exact.groupby('system').filter(lambda g:len(g)>=5 and len(pairs(g)[0])>=3)
    return ret
def main():
    d=read(); models=js(R/'models.json')
    p=pd.read_parquet(R/'scores.parquet')[KEYS];ml=pd.read_parquet(R/'ml.parquet')
    assert set(ml.index)==set(d.obs_id[d.target_group])
    both=p.join(ml)
    save(d[['obs_id','formula','system','Dmm','tier']].join(both,on='obs_id'),R/'predictions.csv')
    prevp=pd.read_csv('round6/predictions.csv').set_index('obs_id')
    kept=d[d.old_Dmm.notna()]
    assert np.allclose(p.loc[kept.obs_id,KEYS],prevp.loc[kept.obs_id,KEYS],atol=1e-8,equal_nan=True)
    grids=[];metrics=[];choices=[];checks=[];memo={};counts=[]
    for k,x in variants7(d).items():
        for s,g in x.groupby('system'):
            run_ml=k=='target'
            code=(s,tuple(g.obs_id),tuple(g.Dmm),run_ml)
            if code not in memo:
                S=(both if run_ml else p).loc[g.obs_id]
                z,dd=evaluate_series(g,S,models[s])
                for row in z:
                    row['origin']=g.originating_doi.iat[0]
                    if k in ('target','map','LaT1','no_both','T1_rod'):
                        hi,eq,n=take(S[row['method']].to_numpy(),2)
                        lead,known,_=_leaders(g)
                        choices.append(dict(subset=k,system=s,method=row['method'],known=known,
                          leaders_or_candidates=' | '.join(sorted(g.formula[lead])),fixed=' | '.join(sorted(g.formula[hi])),
                          choose=n,tied_pool=' | '.join(sorted(g.formula[eq])),hit2=row['hit2'],lower=row['hit2_lower'],upper=row['hit2_upper']))
                gg=list(grid(g,models[s],KEYS))
                memo[code]=(z,gg);checks.extend(dd)
            z,gg=memo[code]
            metrics.extend(dict(row,subset=k) for row in z)
            grids.extend(dict(row,subset=k) for row in gg)
            counts.append(dict(subset=k,system=s,n=len(g),exact=(g.high==g.low).sum(),pairs=len(pairs(g)[0])))
    m=pd.DataFrame(metrics);gridf=pd.DataFrame(grids)
    totals=[];tests=[];loo=[]
    for k,x in m.groupby('subset'):
        a,b,c=summary_stats(x,gridf[gridf.subset==k])
        totals.extend(a);tests.extend(b);loo.extend(c)
    for name,x in [('series_metrics',m),('grids',gridf),('choices',choices),('diagnostics',checks),
                   ('summary',totals),('paired',tests),('leave_out',loo),('counts',counts)]:save(x,R/(name+'.csv'))
    print(pd.DataFrame(totals).query("subset=='target' and method in ['W','H','negP','RF','entropy','negMax']")[['method','systems','sources','C','hit2','random2']].to_string(index=False))
if __name__=='__main__':main()

