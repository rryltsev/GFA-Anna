from .metrics import *
from .predict import tables,calc
from .physics import predict_system,score_compositions
from .ml import SEEDS,fit_one,matrix
import itertools
def labels():
    raw=pd.read_parquet('data/observations.parquet')
    d=raw[(raw.track=='meltspin')&raw.components.eq(3)].copy()
    models=js('data/solutions.json')
    groups=['system','composition_id']
    allscores=[];aux=[]
    for rule in ['strict','any_AM','all_AM','AM_CR','exclude_AC_QC','Ren_rounded']:
        if rule=='Ren_rounded':
            g=raw[(raw.nominal=='CoVZr')&(raw.track=='sputter')].copy()
            g[['x1','x2','x3']]=np.array([list(parse(f).values()) for f in g.formula])/g.sum_atpct.to_numpy()[:,None]
            g['system']='Co-V-Zr';g['seen']=False;g['high']=g.low
        else:
            g=d.copy()
            if rule in ('AM_CR','exclude_AC_QC'):g=g[g.phase.isin(['AM','CR'])]
            if rule in ('strict','exclude_AC_QC'):g=g[g.exclusion_reason.eq('')]
            elif rule=='AM_CR':g=g[g.groupby(groups).low.transform('nunique')==1]
            else:g['low']=g.groupby(groups).low.transform('max' if rule=='any_AM' else 'min')
            g=g.drop_duplicates(groups);g['high']=g.low
        for s,h in g.groupby('system'):
            if len(h)<2:continue
            i,j=pairs(h)
            if not len(i):continue
            S=calc(h,models[s])
            for m in ['W','H','negP','negMax','A0','entropy','delta']:
                z=S[m].to_numpy()
                if np.isfinite(z).all():allscores.append(dict(rule=rule,method=m,system=s,n=len(h),seen=h.seen.iat[0],C=win(z,i,j)/len(i),hit2=top(z,2,h.low.to_numpy()==1)))
        aux.append(dict(rule=rule,n=len(g),systems=g.system.nunique(),n_am=g.low.sum()))
    save(allscores,'data/label_variants.csv');save(aux,'data/label_counts.csv')
def others():
    g=pd.read_csv('series_metrics.csv')
    methods=['W','negP','negMax','entropy','delta','fixed','H','A0','RF']
    out=[];fail=[]
    for t,dd in g.groupby('track'):
        for label,f in categories(dd):
            if f.empty:continue
            z=f.pivot(index=['system','series_id'],columns='method',values=['C','hit2'])
            for k in ['C','hit2']:
                if not set(methods)<=set(z[k].columns):continue
                a=z[k][methods].dropna().groupby(level=0).mean()
                if len(a):out.append(dict(track=t,scope=label,metric=k,n=len(a),**a.mean().to_dict()))
            if 'W' not in z.hit2:continue
            for m in ['W','W_reserve','H','A0','negP','RF']:
                if m in z.hit2:
                    x=z.hit2[m]
                    fail.append(dict(track=t,scope=label,method=m,n=len(x),available=x.count(),hit_zero=x.fillna(0).groupby(level=0).mean().mean(),hit_conditional=x.groupby(level=0).mean().mean()))
    save(out,'data/common_support.csv');save(fail,'data/failure_policy.csv')
    p=pd.read_parquet('predictions_oof.parquet')
    x=pd.read_parquet('data/analysis.parquet')
    z=p.merge(x[['obs_id','formula','x1','x2','x3','Tg','Tx','Tl','fidelity','target']],on='obs_id',validate='1:1')
    thermal=[];sens=[]
    for (t,s,ser),h in z.groupby(['track','system','series_id']):
        if h.target.iat[0]!='Dmax_mm':continue
        if len(h)<2:continue
        for m,v in {'Trg':h.Tg/h.Tl,'gamma':h.Tx/(h.Tg+h.Tl),'DeltaTx':h.Tx-h.Tg}.items():
            a=h[(v.notna())&(h.Tl>h.Tg)&(h.Tg>0)&(h.Tx>h.Tg)]
            if len(a)<2:continue
            i,j=pairs(a)
            if len(i):
                for k,u in [(m,v.loc[a.index]),('W',a.W),('negP',a.negP)]:
                    if u.notna().all():thermal.append(dict(track=t,system=s,series=ser,temperature_input=m,method=k,C=win(u.to_numpy(),i,j)/len(i),pairs=len(i)))
        if t!='rod' or len(h)<5:continue
        for label,a in [('full',h),('exact_only',h[h.low==h.high])]:
            i,j=pairs(a)
            for m in ['W','H','A0','negP','RF','RF_P','RF_PW','negMax','entropy','delta','fixed']:
                sc=a[m].to_numpy()
                chosen=take(sc,2)
                best=a.low==a.low.max()
                for ix,r in enumerate(a.itertuples()):
                    prob=1. if chosen[0][ix] else (chosen[2]/chosen[1].sum() if chosen[1][ix] else 0.)
                    sens.append(dict(system=s,scope=label,method=m,obs_id=r.obs_id,formula=r.formula,low=r.low,high=r.high,
                        p_select_2=prob,leader=best.iloc[ix],score=sc[ix],C=win(sc,i,j)/len(i),hit2=top(sc,2,best.to_numpy()),n=len(a)))
    save(thermal,'data/thermal.csv');save(sens,'data/rod_choices.csv')
    rec=[];alt=[]
    grid=pd.read_parquet('outputs/phys_grid_predictions.parquet')
    models=js('data/solutions.json')
    for s,h in z[(z.track=='rod')].groupby('system'):
        if len(h)<5:continue
        mod=models[s];p=np.array(mod['centres']['W'])
        for m in ['W','negP','H','A0']:
            q=grid[(grid.system==s)&(grid.step==1)&(grid.suppression==5)&(grid.method==m)].iloc[0]
            for i in [1,2]:
                a=np.array([q['p%d_%d'%(i,j)] for j in [1,2,3]])
                rec.append(dict(system=s,method=m,rank=i,**dict(zip(['at1','at2','at3'],a*100)),formula=''.join(f'{e}{v*100:.0f}' for e,v in zip(s.split('-'),a)),nearest_TV=50*abs(h[['x1','x2','x3']].to_numpy()-a).sum(1).min(),status='proposed_only_process_constraints_unverified'))
        X=np.array([(i,j,100-i-j) for i in range(1,99) for j in range(1,100-i)])/100
        scores=score_compositions(X,mod);r=lambda k:pd.Series(scores[k]).rank(pct=True).to_numpy()
        diff=r('W')-r('negP')
        for k in [1,-1]:
            i=(diff*k).argmax();a=X[i]
            alt.append(dict(system=s,favors='W' if k==1 else 'negP',rank_gap=diff[i],**dict(zip(['at1','at2','at3'],a*100)),
                nearest_TV=50*abs(h[['x1','x2','x3']].to_numpy()-a).sum(1).min(),status='diagnostic_grid_only'))
    save(rec,'recommendations.csv');save(alt,'data/disagreement.csv')
def tests():
    import gzip
    r=registration()
    assert normalize(parse('Al20(Ce0.75Cu0.25)80'))=={'Al':.2,'Ce':.6,'Cu':.2}
    assert set(normalize(parse('Al99.96Cu0.04Ni0')))=={'Al','Cu'}
    assert np.isclose(normalize(parse('Al99.96Cu0.04Ni0'))['Cu'],.0004)
    for f in ['Mg99Cu0Ni0','Mm20Cu80','Al10(Cu20']:
        try:normalize(parse(f))
        except ValueError:continue
        raise AssertionError(f)
    for a,b,open_a,open_b,expected in [(5,5,1,0,1),(5,5,0,0,0),(5,5,0,1,1),(5,4,1,0,0),(5,6,0,0,1)]:
        g=pd.DataFrame(dict(target=['mm']*2,low=[0,b],high=[a,np.inf],open_high=[open_a,1],open_low=[0,open_b]))
        assert len(pairs(g)[0])==expected
    for n in range(2,7):
        for j in [1,2]:
            for k in [1,2]:
                y=np.arange(n)<j
                assert abs(top(np.ones(n),k,y)-np.mean([y[list(c)].any() for c in combinations(range(n),k)]))<1e-10
    assert -np.log10(1.)>-np.log10(10.)
    assert win(np.array([1.,1.]),[0],[1])==.5
    d=pd.read_parquet('data/analysis.parquet').set_index('obs_id',drop=False)
    assert not d.duplicated(['track','series_id','composition_id']).any()
    assert d[d.track=='rod'].groupby('series_id').size().ge(5).sum()==3
    assert np.allclose(d[['x1','x2','x3']].sum(1),1)
    assert not len(pairs(d[(d.track=='sputter')&d.system.eq('Fe-Nb-Ti')])[0])
    checks=0
    for t in d.track.unique():
        f=P('splits/'+t+'.json')
        if not f.is_file():continue
        count={}
        for split in js(f):
            a,b=[d.loc[split[k]] for k in ['train','test']]
            assert set(a.system).isdisjoint(b.system)
            assert set(a.composition_id).isdisjoint(b.composition_id)
            if a.target.nunique() and a.target.iat[0]!='AM':
                assert set(a.originating_doi).difference(['','unknown','nan']).isdisjoint(b.originating_doi)
            checks+=1
            for v in b.obs_id:count[v]=count.get(v,0)+1
        assert set(count.values())=={3} and set(count)==set(d[d.track==t].obs_id)
    f=js('splits/rod.json')[1]
    train=d.obs_id.isin(f['train']);test=d.obs_id.isin(f['test'])
    a=d[train|test].reset_index(drop=True)
    x=matrix(a,pd.read_parquet('data/physics.parquet'))['M']
    A=a.obs_id.isin(f['train']).to_numpy();y=a.low.to_numpy().copy()
    def fit():return fit_one('RF',x[A],x[~A],np.log10(y[A]),a.system.to_numpy()[A],SEEDS[0],False,trees=30)
    v=fit();y[~A]=y[~A][::-1];assert np.array_equal(fit(),v)
    g=pd.read_csv('outputs/replay_summary.csv').set_index('method')
    assert np.allclose(g.loc[['W','W10','H'],'C'],[.71852,.74471,.76510],atol=5.e-6)
    assert sha('data/D13_pilot.csv')==P('reference/rc.sha256').read_text().strip()
    m=pd.read_csv('data/matbench_summary.csv').iloc[0];assert m.n==5680 and round(m.AUC_probability,4)==.9899 and round(m.BA,4)==.9603
    metric=pd.read_csv('series_metrics.csv');p=metric.query("track=='rod' and n>=5 and method=='W'")
    assert p.pairs.sum()==56 and len(p)==3
    with gzip.open('splits/strict.json.gz','rt',encoding='utf8') as file:
        strict=json.load(file)
    chem=d.system.to_dict()
    compounds=d.composition_id.to_dict()
    cache={}
    for fold in strict['folds']:
        key=fold['train_key']
        if key not in cache:
            train=strict['train'][key]
            cache[key]=({chem[i] for i in train},{compounds[i] for i in train})
        sys,comps=cache[key]
        assert comps.isdisjoint(compounds[i] for i in fold['test'])
        if not fold['name'].endswith('_known'):
            assert sys.isdisjoint(chem[i] for i in fold['test'])
    if P('data/crab.parquet').exists():
        c=pd.read_parquet('data/crab.parquet')
        assert c.index.is_unique and set(c.index)==set(d[d.track=='meltspin'].obs_id)
        assert c.CrabNet.between(0,1).all()
    summary=js('outputs/phys_validation.json')
    assert summary['n_permutations']==54 and summary['max_centre_abs_error']<2e-8
    assert all(sha(k)==h for k,h in js('inputs/bulk_closed.json')['registered_sha256'].items())
    write('logs/validation.json',dict(status='passed',folds=checks,transfer_checks=len(strict['folds']),primary_series=len(p),pairs=int(p.pairs.sum()),official_IDs=5680,
        checks=['composition units and unknown components','intervals and ties','unilateral classes','no repeated composition per series','RF blind labels','no test chemistry or origin in training','pilot SHA256','stage 0 replay','official OOF','centres and permutations','closed inputs']))
if __name__=='__main__':labels();others();tests()
