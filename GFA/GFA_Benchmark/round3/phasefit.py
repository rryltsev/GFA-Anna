"""Separate phase-inventory branch. Input chemistry and competing phases precede outcomes."""
from round3.cohort import *
from round3.score import grid, summary_stats
from gfa_bench.metrics import evaluate_series, take
from gfa_bench.physics import score_compositions
from gfa_bench.predict import tables
from branch_H.method.hphase import inventory_models, METHODS
from branch_H.method.diagnostics import centre_rows, correction_rows
O=P('round3/h15'); L=P('round3/phases')
def run():
    O.mkdir(exist_ok=True)
    r,h=tables()
    inv=pd.read_csv(L/'allowlist.csv')
    avail=set(inv[inv.scope.str.startswith('reviewed')].system)
    supported=sorted(avail&set(js(R/'locked.json')['systems']))
    assert len(supported)>0
    src=[L/'phases.csv',L/'allowlist.csv',P('branch_H/method/hphase.py'),R/'locked.json',P('gfa_bench/phys_phases.py')]
    write(O/'inputs.json',dict(sha256={str(f):sha(f) for f in src},systems=supported,policy='Subsets fixed by source review; no fitting. Each scenario is evaluated independently.'))
    allmodels={mo:inventory_models(L/'phases.csv',supported,r,h,mode=mo) for mo in ['core','binary','extended']}
    write(O/'models.json',allmodels)
    d=read();p=pd.read_parquet(R/'scores.parquet')
    measures=[];grids=[];corr=[];centres=[];prows=[];choices=[];summ=[];test=[];lout=[]
    cov=pd.read_csv(R/'coverage.csv')
    novel=set(cov.system[~cov.original_RF])
    previous=set(pd.read_csv('branch_H/results/series.csv').system)
    assert len(previous)==6 and previous<=set(supported)
    ids=[*METHODS,'negP','entropy']
    for mode,models in allmodels.items():
        for s,m in models.items():
            g=d[d.system==s];X=g[['x1','x2','x3']].to_numpy()
            zz=score_compositions(X,m);S=pd.DataFrame({k:zz[k] for k in ids},index=g.obs_id)
            assert np.allclose(S[['H','W','negP']],p.loc[g.obs_id,['H','W','negP']],atol=1e-8)
            out,_=evaluate_series(g,S,m)
            for a in out:
                a.update(mode=mode,origin=g.originating_doi.iat[0],n_phases=len(m['phases']),collection=g.collection.iat[0]);measures.append(a)
                hi,eq,n=take(S[a['method']].to_numpy(),2)
                choices.append(dict(mode=mode,system=s,method=a['method'],fixed=' | '.join(sorted(g.formula[hi])),choose=n,tied_pool=' | '.join(sorted(g.formula[eq])),hit2=a['hit2']))
            centres.extend(dict(row,mode=mode) for row in centre_rows(s,m))
            corr.extend(dict(row,mode=mode) for row in correction_rows(s,m))
            prows.append(g[['obs_id','formula','Dmm','system']].join(S,on='obs_id').assign(mode=mode))
            grids.extend(dict(a,mode=mode) for a in grid(g,m,ids))
    z=pd.DataFrame(measures);gr=pd.DataFrame(grids)
    for mode,xx in z.groupby('mode'):
        xx=xx[xx.collection.isin(['bounds','primary','baseline'])]
        for flavor,sel in [('all',xx),('numeric',xx[xx.collection!='bounds']),('without_AgCuZr',xx[xx.system!='Ag-Cu-Zr']),
            ('novel_numeric',xx[xx.system.isin(novel)&xx.collection.ne('bounds')]),
            ('previous6',xx[xx.system.isin(previous)]),('newphases',xx[~xx.system.isin(previous)]),
            ('novel',xx[xx.system.isin(novel)]),('novel_noscreen',xx[xx.system.isin(novel-set(cov.system[cov.screened]))])]:
            if not len(sel):continue
            totals,t,l=summary_stats(sel.assign(subset=mode+'_'+flavor),gr[gr['mode']==mode])
            summ+=totals;test+=t;lout+=l
    for file,df in [('series',z),('centres',centres),('balances',corr),('grids',gr),('summary',summ),('paired',test),('leave_out',lout),('choices',choices),('predictions',pd.concat(prows))]:
        save(df,O/(file+'.csv'))
    old=pd.read_csv('branch_H/results/series.csv').set_index(['mode','system','method']).C
    assert np.allclose(old,z.set_index(['mode','system','method']).C.reindex(old.index),equal_nan=True)
    print(supported)
    print(z[z['mode']=='core'].pivot(index='system',columns='method',values='C').round(4).to_string())
    print(pd.DataFrame(summ).query("subset=='core_all'")[['method','systems','rows','pairs','C','known','hit2','free_dist']].round(4))
if __name__=='__main__':run()
