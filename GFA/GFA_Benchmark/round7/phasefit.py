"""Separate phase lock. No phase selection is based on Dmax rankings."""
from round7.cohort import *
from round4.score import grid,summary_stats
from itertools import product
from branch_H.method.hphase import predict_with_rows,import_phases
from gfa_bench.metrics import evaluate_series, take
from gfa_bench.physics import score_compositions
from gfa_bench.predict import tables
from branch_H.method.hphase import inventory_models, METHODS
from branch_H.method.diagnostics import centre_rows, correction_rows
L=R/'phases'
FILES={}
for key,root in [('h15','round5'),('structural','round6'),('partial','round4')]:
    pair=('phases.csv','allowlist.csv') if key=='h15' else (key+'.csv',key+'_allowlist.csv')
    FILES[key]=tuple(P(root,'phases',f) for f in pair)
def verify():check('phase_inputs')
def freeze():
    paths=[f for pair in FILES.values() for f in pair]
    paths.extend([R/'locked.json',P('branch_H/method/hphase.py'),P('gfa_bench/phys_phases.py'),R/'phasefit.py'])
    lock('phase_inputs',paths,design='Reviewed sections core only. Structural inputs and partial sections evaluated separately. All modes and La-C-Al plot sensitivity, no tuning.')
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
    d=read();p=pd.read_parquet(R/'scores.parquet')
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
            if s==LA:
                assert folder=='structural'
                a1=g.copy();a1.high=a1.low;a1.Dmm=a1.low.astype(int).astype(str)
                mm,_=evaluate_series(a1,S,m)
                save(mm,O/('LaC_map_'+mode+'.csv'))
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
        for flavor in ('primary','kept'):
            chosen=design[flavor]
            sel=xx[xx.system.isin(chosen)]
            if not len(sel):continue
            totals,t,l=summary_stats(sel.assign(subset=mode+'_'+flavor),gr[gr['mode']==mode])
            summ+=totals;test+=t;lout+=l
    for file,df in [('series',z),('centres',centres),('balances',corr),('grids',gr),('summary',summ),('paired',test),('leave_out',lout),('choices',choices),('predictions',pd.concat(prows))]:
        save(df,O/(file+'.csv'))
    old=pd.read_csv(P('round6')/folder/'series.csv').set_index(['mode','system','method']).C
    new=z.set_index(['mode','system','method']).C
    common=new.index.intersection(old.index)
    common=common[~common.get_level_values('system').isin([LA,MG])]
    assert np.allclose(old.loc[common],new.loc[common],equal_nan=True)
    q=pd.DataFrame(corr)
    assert set(q.status)<=set(['ok','boundary'])
    assert q[['balance_error','objective_error','max_violation']].max().max()<1e-7
    x=z.pivot(index=['mode','system'],columns='method',values='C')
    assert x[['H','H15']].notna().all().all()
    x['delta']=x.H15-x.H
    save(x.reset_index(),O/'contrast.csv')
    print(folder,x.loc['core',['H','H15','delta']].round(5).to_string())
def run():
    verify()
    for folder in FILES:scenario(folder)

if __name__=='__main__':
    import sys
    if '--freeze' in sys.argv:freeze()
    else:run()
