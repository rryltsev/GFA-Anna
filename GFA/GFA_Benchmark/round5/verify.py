"""Check locked files, source-to-export correspondence, held-out folds and PDF."""
from round5.cohort import *
import pymupdf,sys

def run():
    readings()
    verified={}
    for name in ('run_manifest.json','extension_manifest.json','round3/manifest.json','round4/manifest.json'):
        rec=js(name)['sha256']
        for k,h in rec.items():assert sha(k)==h,k
        verified[name]=len(rec)
    for name in ('design','locked','phase_inputs'):verified[name]=len(check(name)['sha256'])
    d=read();active=d[d.target_group];assert len(active)==188
    hist=js(R/'design.json')
    assert set(active.system)==set(hist['primary']) and set(d.system).isdisjoint(hist['excluded'])
    assert set(active.system)-set(hist['kept'])=={LA}
    assert len(active.originating_doi.unique())==13 and len(active.system.unique())==15
    assert sum(len(pairs(g)[0]) for _,g in active.groupby('system'))==970
    assert len(pairs(tab('La_lower_bounds'))[0])==0
    assert not active[['previous_RF_source','previous_RF_point','previous_RF_system','screened']].any().any()
    assert 'B-Co-Ta' not in set(d.system) and 'B-Co-Ta' in hist['excluded']
    f=js(R/'folds.json');assert len(f)==45
    uu=active.set_index('obs_id')
    for j in f:
        tr=uu.loc[j['train']];te=uu.loc[j['test']]
        assert (tr.low==tr.high).all() and te.system.nunique()==1
        assert not set(te.system)&set(tr.system) and not set(te.originating_doi)&set(tr.originating_doi)
    v=js(R/'audit/current/verified.json');assert v['passed'] and not v['errors'] and v['cells']==39495
    for k,h in v['files'].items():assert sha(k)==h,k
    q=js(R/'audit/current/choices_checked.json')
    assert q['available']==q['files']['choices_all.csv']['rows']==2542
    for k,o in q['files'].items():assert sha(R/k)==o['sha256']
    checks=tab('phases/checks')
    assert len(checks)==69 and checks.validated.all()
    assert len(tab('phases/phases'))==377 and tab('phases/allowlist').system.nunique()==23
    assert tab('phase_audit')['count'].sum()==5928
    rus=lambda p:pd.read_csv(R/(p+'.csv'),sep=';',decimal=',')
    elig=rus('Отбор')
    assert len(elig)==28 and set(elig[elig['Включена']=='да']['Система'])==set(uu.system)
    block=rus('H15_системы');block=block[block['Входит в 15']=='да']
    assert block['Система'].nunique()==14 and block['Ветка'].value_counts().to_dict()=={'Полные сечения':5,'Структуры':8,'Частичные сечения':2}
    for label,ids,n0 in [('Dmax_15',uu.index,164),('Dmax_Nd_резерв',d.obs_id[d.tier=='alternative'],1)]:
        a=rus(label).set_index('ID');assert a.index.is_unique and set(a.index)==set(ids)
        g=d.set_index('obs_id').loc[a.index];p=tab('predictions').set_index('obs_id').loc[a.index]
        assert a['Численный Dmax, мм'].count()==n0
        assert g.formula.tolist()==a['Состав, ат.%'].tolist() and g.system.tolist()==a['Система'].tolist()
        assert np.allclose(g.low.where(g.low==g.high),a['Численный Dmax, мм'],equal_nan=True)
        assert np.allclose(g.low,a['Нижняя граница, мм'].fillna(0)) and np.allclose(g.high,a['Верхняя граница, мм'].fillna(np.inf))
        assert np.array_equal(g.open_low,a['Открыта слева']) and np.array_equal(g.open_high,a['Открыта справа'])
        assert a['Первоисточник'].str.startswith('https://').all()
        for k,col in [('W','W'),('negP','−P'),('H','H'),('RF','RF')]:
            if col in a:assert np.allclose(p[k],a[col],rtol=1e-8,atol=1e-9)
        for name,col in [('h15','H15 сечения'),('structural','H15 структуры'),('partial','H15 частичные')]:
            h=tab(name+'/predictions').query("mode=='core'").set_index('obs_id').reindex(a.index)
            assert np.allclose(h.H15,a[col],rtol=1e-8,atol=1e-9,equal_nan=True)
    g=active[active.system==LA];X=g[['x1','x2','x3']].to_numpy()*100
    i,j=pairs(g)
    base=tab('phase_pairs').query("mode=='core' and folder=='h15' and system=='Cu-Ga-La'").h.to_numpy()
    assert len(base)==14
    b=tab('h15/endpoint_balances').query("system=='Cu-Ga-La'")
    assert b.variant.nunique()==16
    for name,g0 in b.groupby('variant'):
        centers=np.array([list(map(float,v.split('/'))) for v in g0.residual_at])
        z=-abs(X[:,None]-centers).sum(2).min(1)/2
        assert np.array_equal(base,(1+np.sign(np.round(z[j]-z[i],7)))/2)
    with pymupdf.open(R/'Dmax_H15_15.pdf') as pdf:
        assert len(pdf)==len(pdf.get_toc())==5
        assert sum(len(p.get_links()) for p in pdf)==6
        for pg in pdf:
            assert '\ufffd' not in pg.get_text()
            assert all(0<=w[0]<w[2]<=pg.rect.width and 0<=w[1]<w[3]<=pg.rect.height for w in pg.get_text('words'))
    manifest=R/'manifest.json'
    if '--record' in sys.argv:
        assert not manifest.exists()
        files=[k for k in sorted(R.rglob('*')) if k.is_file() and not set(k.parts)&{'cache','__pycache__'} and k!=manifest]
        write(manifest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
            verified=verified,target=dict(systems=15,sources=13,rows=188,numerical=164,pairs=970),
            phase_branches=dict(full=5,reference=8,partial=2),checks=dict(dmax=39495,phases=5928,choices=2542),
            excluded=['cache','__pycache__','manifest.json'],sha256={k.as_posix():sha(k) for k in files}))
    print('OK',verified,'primary 15/188/970','folds 45','endpoint comparisons 224','5 pages 6 links')
    if '--preflight' not in sys.argv:
        hashes=js(manifest)['sha256']
        for k,h in hashes.items():assert sha(k)==h,k
        print('Manifest verified',len(hashes))
if __name__=='__main__':run()

