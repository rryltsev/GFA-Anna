"""Check locked files, source-to-export correspondence, held-out folds and PDF."""
from round6.cohort import *
import pymupdf,sys

def run():
    readings()
    verified={}
    for name in ('run_manifest.json','extension_manifest.json','round3/manifest.json','round4/manifest.json','round5/manifest.json'):
        rec=js(name)['sha256']
        for k,h in rec.items():assert sha(k)==h,k
        verified[name]=len(rec)
    for name in ('design','locked','phase_inputs'):verified[name]=len(check(name)['sha256'])
    d=read();active=d[d.target_group];assert len(active)==203
    hist=js(R/'design.json')
    assert set(active.system)==set(hist['primary']) and set(d.system).isdisjoint(hist['excluded'])
    assert set(active.system)-set(hist['kept'])=={LA}
    assert len(active.originating_doi.unique())==13 and len(active.system.unique())==15
    assert sum(len(pairs(g)[0]) for _,g in active.groupby('system'))==959
    assert len(pairs(tab('La_lower_bounds'))[0])==0
    assert not active[['previous_RF_source','previous_RF_point','previous_RF_system','screened']].any().any()
    assert 'B-Co-Ta' not in set(d.system) and 'B-Co-Ta' in hist['excluded']
    f=js(R/'folds.json');assert len(f)==45
    uu=active.set_index('obs_id')
    for j in f:
        tr=uu.loc[j['train']];te=uu.loc[j['test']]
        assert (tr.low==tr.high).all() and te.system.nunique()==1
        assert not set(te.system)&set(tr.system) and not set(te.originating_doi)&set(tr.originating_doi)
    v=js(R/'audit/current/verified.json');assert v['passed'] and not v['errors'] and v['cells']==46827
    for k,h in v['files'].items():assert sha(k)==h,k
    q=js(R/'audit/current/choices_checked.json')
    assert q['available']==q['files']['choices_all.csv']['rows']==2256
    for k,o in q['files'].items():assert sha(R/k)==o['sha256']
    ph=tab('phases/coverage')
    assert len(ph)==26 and ph.system.nunique()==11 and not ph.full_section_verified.any()
    assert len(tab('phases/structural'))==472 and len(tab('phases/structural_allowlist'))==13
    assert set(hist['primary'])-set(ph.system)=={'B-Co-Mo','B-Co-Nb','B-Co-W','La-Mg-Ni'}
    assert len(tab('bounds_verified'))==12
    assert len(tab('omissions'))==253
    u=tab('omissions').query("branch=='h15'")
    assert len(u)==67 and set(u.loc[u.change.abs()>1e-9,'omitted'])=={'MoCo2B4','W3CoB6'}
    assert set(hist['primary']).isdisjoint(set(registration()['landolt_previously_screened'])|{'Cu-Ga-La','B-Co-Ta'})
    assert set(d.corroboration.dropna()).isdisjoint(d.originating_doi)
    for h in js(R/'light/JNCS_control.json')['checks']:
        row=d[d.formula==h['formula']].iloc[0]
        assert h['Dmm']==row.low==row.high==row.Fig1_mm and row.corroboration=='10.1016/j.jnoncrysol.2014.05.002'
    assert tab('phase_audit')['count'].sum()==5274
    rus=lambda p:pd.read_csv(R/(p+'.csv'),sep=';',decimal=',')
    elig=rus('Отбор')
    assert len(elig)==29 and set(elig[elig['Включена']=='да']['Система'])==set(uu.system)
    block=rus('H15_системы');block=block[block['Входит в 15']=='да']
    assert block['Система'].nunique()==14 and block['Ветка'].value_counts().to_dict()=={'Полные сечения':4,'Структуры':9,'Частичные сечения':2}
    t=rus('Системы_15')
    assert set(t['Система'])==set(active.system) and len(t)==15
    assert t[['Составов','Численных','Границ','Сравнимых пар']].sum().tolist()==[203,159,44,959]
    assert t[['C H15 полное','C H15 частичное','C H15 структуры']].count().tolist()==[4,2,9]
    assert len(rus('Пороговые_ряды'))==12
    for label,ids,n0 in [('Dmax_15',uu.index,159),('Dmax_14',d.obs_id[d.system!=LA],155),('Al_C_La',d.obs_id[d.system==LA],4)]:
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
    assert len(i)==3 and len(set(i))==1 and g.formula.iloc[i[0]]=='La65Al25C10'
    lh=tab('structural/predictions').query("system=='Al-C-La' and mode=='core'").set_index('obs_id').loc[g.obs_id]
    for m,expected in [('W',40.082009319),('H',35.72649254),('H15',38.501755926)]:
        assert np.allclose(lh[m],X[:,1]-expected,atol=1e-6,rtol=0)
    assert (lh.negP.iloc[j].to_numpy()>lh.negP.iloc[i].to_numpy()).all()
    b=tab('omitted_centres')
    assert b.residual.max()<1e-7
    for (k,sy),q0 in b.groupby(['branch','system']):
        models=js(R/k/'models.json')['core']
        g=active[active.system==sy];i,j=pairs(g);X=g[['x1','x2','x3']].to_numpy()*100
        y=tab('omissions');y=y[(y.branch==k)&(y.system==sy)].set_index('omitted')
        assert set(q0.omitted)==set(y.index)|{'all'}
        for name,g0 in q0.groupby('omitted'):
            Y=g0[['x1','x2','x3']].to_numpy()
            prod=g0[['p1','p2','p3']].to_numpy()
            assert np.allclose(.85*Y+.15*prod,np.array(models[sy]['centres']['H']),atol=1e-8,rtol=0)
            centers=Y[g0.status=='ok']*100
            z=-abs(X[:,None]-centers).sum(2).min(1)/2
            c=((1+np.sign(np.round(z[j]-z[i],7)))/2).mean()
            assert abs(c-(y.core.iat[0] if name=='all' else y.loc[name,'without']))<1e-10
    with pymupdf.open(R/'Dmax_H15.pdf') as pdf:
        assert len(pdf)==len(pdf.get_toc())==5
        assert sum(len(p.get_links()) for p in pdf)==15
        for pg in pdf:
            assert '\ufffd' not in pg.get_text()
            assert all(0<=w[0]<w[2]<=pg.rect.width and 0<=w[1]<w[3]<=pg.rect.height for w in pg.get_text('words'))
    manifest=R/'manifest.json'
    if '--record' in sys.argv:
        assert not manifest.exists()
        files=[k for k in sorted(R.rglob('*')) if k.is_file() and not set(k.parts)&{'cache','__pycache__'} and k!=manifest]
        write(manifest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
            software=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,pymupdf=pymupdf.VersionBind),
            verified=verified,target=dict(systems=15,sources=13,rows=203,numerical=159,conditional=1,pairs=959),
            phase_branches=dict(full=4,reference=9,partial=2,omissions=253),checks=dict(dmax=46827,phases=5274,choices=2256),
            excluded=['cache','__pycache__','manifest.json'],sha256={k.as_posix():sha(k) for k in files}))
    print('OK',verified,'conditional 15/203/959','folds 45','phase removals 253','5 pages 15 links')
    if '--preflight' not in sys.argv:
        hashes=js(manifest)['sha256']
        for k,h in hashes.items():assert sha(k)==h,k
        print('Manifest verified',len(hashes))
if __name__=='__main__':run()

