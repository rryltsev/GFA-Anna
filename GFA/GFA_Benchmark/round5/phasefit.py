"""Separate phase lock. No phase selection is based on Dmax rankings."""
from round5.cohort import *
from round4.score import grid,summary_stats
from itertools import product
from branch_H.method.hphase import predict_with_rows,import_phases
from gfa_bench.metrics import evaluate_series, take
from gfa_bench.physics import score_compositions
from gfa_bench.predict import tables
from branch_H.method.hphase import inventory_models, METHODS
from branch_H.method.diagnostics import centre_rows, correction_rows
L=R/'phases'
FILES={'h15':(L/'phases.csv',L/'allowlist.csv')}
for key in ('structural','partial'):
    FILES[key]=tuple(P('round4/phases')/f for f in (key+'.csv',key+'_allowlist.csv'))
def verify():check('phase_inputs')
def freeze():
    paths=[f for pair in FILES.values() for f in pair]
    paths.extend([R/'locked.json',P('branch_H/method/hphase.py'),P('gfa_bench/phys_phases.py'),R/'phasefit.py',
        L/'nrp7.jpg',L/'nrp8.jpg',L/'nrp9.jpg',L/'nd4.jpg'])
    lock('phase_inputs',paths,design='Core reviewed sections primary, binary and extended secondary. Alternative with Al-Fe-Nd, not pooled into target. Check all choices of endpoints, one representative per ternary field. Freeze before phase scores.')
def scenario(folder):
    O=R/folder
    O.mkdir(exist_ok=True)
    r,h=tables()
    file,mask=FILES[folder]
    inv=pd.read_csv(mask)
    avail=set(inv[inv.scope.str.startswith('reviewed')].system) if folder=='h15' else set(inv.system)
    supported=sorted(avail&set(js(R/'locked.json')['systems']))
    assert len(supported)>0
    write(O/'inputs.json',dict(sha256=sha(R/'phase_inputs.json'),systems=supported,source=str(file),eligibility=str(mask)))
    allmodels={mo:inventory_models(file,supported,r,h,mode=mo,allowlist=mask) for mo in ['core','binary','extended']}
    write(O/'models.json',allmodels)
    d=read();d=d[d.tier!='sensitivity'];p=pd.read_parquet(R/'scores.parquet')
    measures=[];grids=[];corr=[];centres=[];prows=[];choices=[];summ=[];test=[];lout=[]
    design=js(R/'design.json')
    for system,m in allmodels['core'].items():
        assert m.get('phase_scope') and len(m['phases'])>3
        if 'n_core_including_elements' in inv.columns:
            assert len(m['phases'])==int(inv.set_index('system').loc[system,'n_core_including_elements']),system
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
        for flavor in ('primary','alternative','kept','both'):
            chosen=design[flavor] if flavor!='both' else supported
            sel=xx[xx.system.isin(chosen)]
            if not len(sel):continue
            totals,t,l=summary_stats(sel.assign(subset=mode+'_'+flavor),gr[gr['mode']==mode])
            summ+=totals;test+=t;lout+=l
    for file,df in [('series',z),('centres',centres),('balances',corr),('grids',gr),('summary',summ),('paired',test),('leave_out',lout),('choices',choices),('predictions',pd.concat(prows))]:
        save(df,O/(file+'.csv'))
    old=pd.read_csv(P('round4')/folder/'series.csv').set_index(['mode','system','method']).C
    new=z.set_index(['mode','system','method']).C
    common=new.index.intersection(old.index)
    assert np.allclose(old.loc[common],new.loc[common],equal_nan=True)
    q=pd.DataFrame(corr)
    assert set(q.status)<=set(['ok','boundary'])
    assert q[['balance_error','objective_error','max_violation']].max().max()<1e-7
    x=z.pivot(index=['mode','system'],columns='method',values='C')
    assert x[['H','H15']].notna().all().all()
    x['delta']=x.H15-x.H
    save(x.reset_index(),O/'contrast.csv')
    print(folder,x.loc['core',['H','H15','delta']].round(5).to_string())
def endpoints():
    # Hold binary coordinates fixed and take each high/low combination once.
    d=read();d=d[d.tier!='sensitivity'];r,h=tables();rows=import_phases(FILES['h15'][0])
    targets={LA:[('LaCu8.87Ga4.13','LaCu5.93Ga7.07'),('LaCu4.16Ga0.84','LaCu2.87Ga2.13'),
                 ('LaCu1.63Ga2.37','LaCu0.58Ga3.42'),('LaCu1.72Ga0.28','LaCu0.79Ga1.21')],
             ND:[('Al8Fe4Nd','Al8.7Fe3.3Nd'),('Nd30Fe62Al8','Nd30Fe45Al25')]}
    cases=[];balances=[]
    for s,pairs0 in targets.items():
        g=d[d.system==s];X=g[['x1','x2','x3']].to_numpy()
        formulas={q['formula'] for q in rows if q['system']==s}
        assert all(set(t)<=formulas for t in pairs0)
        for index,f in enumerate(product(*pairs0)):
            update={p[0]:v for p,v in zip(pairs0,f)}
            jrows=[dict(q,formula=update.get(q['formula'],q['formula'])) if q['system']==s else q for q in rows]
            m=predict_with_rows(s,r,h,jrows,'core')
            z=score_compositions(X,m)
            scores=pd.DataFrame({k:z[k] for k in ['H','H15']},index=g.obs_id)
            a,_=evaluate_series(g,scores,m)
            corr=correction_rows(s,m)
            balances.extend(dict(j,variant=index) for j in corr if j['method']=='H15')
            for row in a:cases.append(dict(row,variant=index,coordinates=' | '.join(f)))
    save(cases,R/'h15/endpoints.csv');save(balances,R/'h15/endpoint_balances.csv')
    assert len(cases)==40 and len(balances)==40
    assert max(u['balance_error'] for u in balances)<1e-7
def run():
    verify()
    for folder in FILES:scenario(folder)
    endpoints()
if __name__=='__main__':
    import sys
    if '--freeze' in sys.argv:freeze()
    else:run()
