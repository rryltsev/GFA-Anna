from dataio import *
def extra_checks(c,out):
    base=L/'assets'
    for p in ['extra/M05_author_check.csv','extra/M05_order.csv','extra/M09_LaAlC.csv','extra/M09_overlap.csv','xlit/literature_overlap.csv','xlit/checks.txt','extra/pdf_sources.json']:
        shutil.copyfile(base/p,out/P(p).name)
    shutil.copyfile(K/'checks/U00_overlap.csv',out/'U00_overlap.csv')
    h=read(out/'M13_check.csv')
    assert len(h)==25 and h.max_abs_reconstructed.max()<1.e-8
    d=read(out/'labels.csv');p=read(out/'predictions.csv')
    if not c.get('new_csv'):
        assert (d.sum_raw==100.1).sum()==3
        kim=read(out/'by_system.csv').query("variant=='phase_adaptation' and model_id=='KIM' and system=='B-Co-W'")
        assert len(kim)==1 and np.isclose(kim.C.iloc[0],56/82)
    # Explicit refusals for out-of-task or inaccessible registry entries.
    z=read(out/'unavailable.csv').merge(d[['obs_id','system','series_id','source_group','panel']],on='obs_id')
    z=z.rename(columns={'series_id':'series'});z['variant']='unavailable';z['fold']='none'
    write(out/'expected_predictions.csv',pd.concat([p,z],ignore_index=True))
    # Preserve all strict complete-series scores, including exactly tied predictions.
    x=p[p.variant=='strict'].pivot(index='obs_id',columns='model_id',values='score')
    from metrics import metric,eps
    pairs=[]
    for sid,g in d.groupby('series_id'):
        a,b0=np.where(g.low.to_numpy()[:,None]<g.low.to_numpy());ids=g.obs_id.to_numpy()
        for k,v in x.loc[g.obs_id].items():
            if not np.isfinite(v).all():continue
            vals=v.to_numpy();delta=vals[b0]-vals[a];score=np.where(abs(delta)<=eps(k,c),.5,(delta>0).astype(float))
            pairs.extend((sid,k,lo,hi,pt)for lo,hi,pt in zip(ids[a],ids[b0],score))
    write(out/'pair_scores.csv',pd.DataFrame(pairs,columns=['series','model_id','lower_id','higher_id','credit']))
    # No signs selected using responses. Only this separate diagnostic chooses a best rule.
    t=read(out/'by_series.csv').query("variant=='strict'")
    b=t[t.model_id.str.match('(plus|minus)[123]$')].copy()
    b['element']=[s.split('-')[int(k[-1])-1] for s,k in zip(b.system,b.model_id)]
    b['posthoc_best_C']=b.C==b.groupby('series').C.transform('max')
    write(out/'fraction_diagnostic.csv',b)
    u=read(out/'area.csv')
    q=u[(u['mode']=='area')&(u.q==.2)&(u.threshold==5)].pivot(index=['system','series','model_id'],columns='cells',values=['R','F','U'])
    q.columns=[str(k)+'_'+str(n)for k,n in q.columns];write(out/'convergence.csv',q.reset_index())
    f=read(out/'funnel.csv');f=f[f.status=='ok']
    keys=['filter','second','q'];cols=['fraction','loss_good1','loss_leader1','loss_good2_extra','loss_leader2_extra','hit2','best2_mm','regret2_mm']
    fs=f.groupby(keys+['system'])[cols].mean().reset_index()
    agg=fs.groupby(keys)[cols].mean();agg['systems']=fs.groupby(keys).system.size()
    write(out/'funnel_summary.csv',agg.reset_index())
    # Source material of the original extra studies remains frozen at R9.
    prop=[]
    for s in sorted(d.system.unique()):
        for e in s.split('-'):prop.append((s,e,radii.get(e),'pm','inputs/pilot_properties.json'))
        for i,j in itertools.combinations(s.split('-'),2):prop.append((s,i+'-'+j,heats.get((i,j)),'kJ/mol','raw/tak.tsv'))
    write(out/'reference_properties.csv',pd.DataFrame(prop,columns=['system','parameter','value','units','source']))
    if (L/'control/smoke/smoke_result.json').is_file():shutil.copyfile(L/'control/smoke/smoke_result.json',out/'environment/extension_test.json')
