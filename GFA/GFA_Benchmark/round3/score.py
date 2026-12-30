"""Unblind frozen predictions. Multiple subsets are diagnostic, not model selection."""
from round3.cohort import *
from gfa_bench.metrics import evaluate_series, take, top, binomtest
from gfa_bench.phys_grid import _hull, _leaders, _first,triangle_interior
from gfa_bench.physics import score_compositions
from scipy.stats import rankdata
KEYS=['W','negP','H','A0','negMax','entropy','delta','fixed','Hneg','Wa','equi','negHR','W_reserve','A0rank2','Wcompat','F_1300','F_1600']
def grid(g,model,methods):
    lead,known,q=_leaders(g)
    X=g[['x1','x2','x3']].to_numpy()
    dim,area,inside=_hull(X)
    for step in (1.,.5):
        A=triangle_interior(step);S=score_compositions(A,model)
        for name in methods:
            if name not in S or not np.isfinite(S[name]).all():continue
            z=S[name];p=_first(z)
            tv=100*abs(A-A[p]).max(1)
            for sep in (5,0,10):
                ix=[p]
                if not(name in ('H','Hneg','A0','HE','H15','HE15','W10','C0peaks','A0rank2') and len(model['centres'].get(name,[]))==1):
                    ix.append(_first(z,(tv>=sep-1e-9)&(tv>0)))
                proposals=A[ix];assert (proposals>0).all()
                d=(50*abs(proposals[:,None]-X[None,lead]).sum(2)).min(0)
                rec=dict(system=g.system.iat[0],method=name,step=step,separation=sep,dim=dim,known=known,n_proposed=len(ix),
                         inside=int(inside(proposals).sum()),best_distance=min(d) if known else np.nan,
                         lower=min(d),upper=min(d) if known else max(d),within5=float(min(d)<=5+1.e-9) if known else np.nan)
                for i,v in enumerate(proposals,1):
                    rec[f'proposal{i}']=''.join(f'{e}{w*100:g}' for e,w in zip(g.system.iat[0].split('-'),v))
                    rec[f'inside{i}']=bool(inside(v[None])[0])
                yield rec
def summary_stats(a,gr):
    totals=[];tests=[];loo=[]
    for group,xx in a.groupby('subset'):
        for k,z in xx.groupby('method'):
            gs=gr[(gr.method==k)&gr.system.isin(z.system)&gr.separation.eq(5)&gr.step.eq(1)]
            totals.append(dict(subset=group,method=k,systems=len(z),sources=z.origin.nunique(),rows=z.n.sum(),pairs=z.pairs.sum(),
             C=z.C.mean(),C_median=z.C.median(),C_micro=z.correct.sum()/z.pairs.sum(),known=z.hit2.count(),hit1=z.hit1.mean(),
             hit2=z.hit2.mean(),random2=z.rand2.mean(),low2=z.hit2_lower.mean(),high2=z.hit2_upper.mean(),
             free_dist=gs.best_distance.mean(),within5=gs.within5.mean(),inside=gs.inside.sum(),n_grid=gs.n_proposed.sum()))
        for left,right in [('W','negP'),('W','H'),('W','A0'),('H','negP'),('W','negMax'),('W','entropy'),('W','delta'),('W','fixed'),('W','RF'),('RF_PW','RF_P'),('RF_PH','RF_P'),('H15','H'),('HE15','HE'),('W10','W')]:
            for metric in ['C','hit2']:
                t=xx.pivot(index=['system','origin'],columns='method',values=metric)
                if not {left,right}<=set(t.columns):continue
                t=t[[left,right]].dropna()
                if not len(t):continue
                ds=t[left]-t[right]
                for name,delta in [('system',ds),('publication',ds.groupby(level='origin').mean())]:
                    arr=delta.to_numpy();n=len(arr);rng=np.random.default_rng(20261228)
                    low,high=np.quantile(rng.choice(arr,size=(10000,n)).mean(1),[.025,.975])
                    pos,neg=int(sum(arr>1e-9)),int(sum(arr< -1.e-9))
                    tests.append(dict(subset=group,block=name,left=left,right=right,metric=metric,n=n,delta=arr.mean(),low=low,high=high,pos=pos,tie=n-pos-neg,neg=neg,
                       p_sign=binomtest(pos,pos+neg).pvalue if pos+neg else 1.))
                    if n>1 and left=='W' and right=='negP':
                        for idx,v in delta.items():
                            loo.append(dict(subset=group,block=name,metric=metric,excluded=idx[0] if name=='system' else idx,delta=(arr.sum()-v)/(n-1)))
    return totals,tests,loo
def groups(c):
    core=c.kind.isin(['baseline','primary','bounds'])
    groups={'main':core,'additional':core&~c.kind.eq('baseline'),'additional_numeric':c.kind.eq('primary'),
        'baseline':c.kind.eq('baseline'),'numeric':core&~c.kind.eq('bounds'),'only_bounds':c.kind.eq('bounds'),
        'no_old_RF':core&~c.original_RF,'no_old_RF_no_screen':core&~c.original_RF&~c.screened,'no_supersets':core&~c.old_superset,
        'no_screen':core&~c.screened,'no_tc':core&~c.system.eq('Cu-Ga-Zr'),'n10':core&c.n.ge(10),
        'thresholds':c.kind.eq('thresholds'),'secondary':c.kind.eq('support'),'no_patents':core&~c.origin.str.lower().str.startswith(('us','cn')),
        'exact_all':core&c.n.eq(c.exact),'numeric_strict':core&~c.source.isin(['Duan08Ag','Duan08Be','Zhang04','Xu13','PtUS18b']),
        'without_Mg':core&~c.system.str.contains('Mg'),'without_Pt':core&~c.system.str.contains('Pt'),'without_Co':core&~c.system.str.contains('Co')}
    new=core&~c.original_RF
    groups.update(novel=new,previous20=core&c.wave.eq('prior'),previous12=new&c.wave.eq('prior'),added=c.wave.eq('add'),
        novel_noscreen=new&~c.screened,novel_unexposed=new&~c.screened&~c.old_superset&~c.old_ref,
        novel_nosuperset=new&~c.old_superset,novel_nopatents=new&~c.origin.str.lower().str.startswith(('us','cn')),
        novel_multi=new&~c.system.eq('B-Co-Er'),novel_all_exact=new&c.n.eq(c.exact),novel_n10=new&c.n.ge(10),
        novel_noMg=new&~c.system.str.contains('Mg'),novel_noPt=new&~c.system.str.contains('Pt'),novel_noCo=new&~c.system.str.contains('Co'))
    groups.update(novel_numeric=new&c.exact.gt(0), novel_numeric_noscreen=new&c.exact.gt(0)&~c.screened,
        novel_newsources=new&~c.old_ref,novel_numeric_multi=new&c.exact.gt(0)&~c.system.eq('B-Co-Er'),
        novel_numeric_nosuperset=new&c.exact.gt(0)&~c.old_superset,novel_newrefs_clean=new&~c.screened&~c.old_ref)
    return {k:set(c.system[v]) for k,v in groups.items()}
def main():
    d=read();models=js(R/'models.json');c=pd.read_csv(R/'coverage.csv')
    ml=pd.read_parquet(R/'ml.parquet');p=pd.read_parquet(R/'scores.parquet')[KEYS].join(ml)
    save(d[['obs_id','formula','system','Dmm']].join(p,on='obs_id'),R/'predictions.csv')
    grids=[];metrics=[];choices=[];diags=[]
    for s,g in d.groupby('system'):
        S=p.loc[g.obs_id];model=models[s];rows,dd=evaluate_series(g,S,model)
        for row in rows:
            row['origin']=g.originating_doi.iat[0];row['collection']=g.collection.iat[0]
            z=S[row['method']].to_numpy()
            hi,eq,k=take(z,2)
            lead,known,_=_leaders(g)
            choices.append(dict(system=s,method=row['method'],known=known,leaders_or_candidates=' | '.join(sorted(g.formula[lead])),
                 fixed=' | '.join(sorted(g.formula[hi])),choose=k,tied_pool=' | '.join(sorted(g.formula[eq])),
                 hit2=row['hit2'],lower=row['hit2_lower'],upper=row['hit2_upper']))
        diags.extend(dd);metrics.extend(rows);grids.extend(grid(g,model,KEYS))
    metrics=pd.DataFrame(metrics);gr=pd.DataFrame(grids)
    save(metrics,R/'series_metrics.csv');save(gr,R/'grids.csv');save(choices,R/'choices.csv');save(diags,R/'diagnostics.csv')
    gr1=gr[gr.separation.eq(5)&gr.step.eq(1)&gr.method.isin(['W','negP','H','A0'])]
    save(gr1,R/'recommendations.csv')
    x=pd.concat([metrics[metrics.system.isin(u)].assign(subset=k) for k,u in groups(c).items()])
    totals,tests,loo=summary_stats(x,gr)
    save(totals,R/'summary.csv');save(tests,R/'paired.csv');save(loo,R/'leave_out.csv')
    wide=metrics.pivot(index='system',columns='method',values='C')
    comp=c.set_index('system').join(wide[['W','negP','H','A0','negMax','RF']]);comp['difference']=comp.W-comp.negP
    save(comp.reset_index(),R/'systems.csv')
    # Links between experimental, physical and ML rows checked via the stable observation id.
    for key,ref in [('W',.7993827160493827),('negP',.5992063492063492)]:
        assert abs(next(r['C'] for r in totals if r['subset']=='baseline' and r['method']==key)-ref)<1e-8
    print(pd.DataFrame(totals).query("subset=='main' and method in ['W','negP','H','A0','negMax','RF']").round(4).to_string(index=False))
if __name__=='__main__':main()
