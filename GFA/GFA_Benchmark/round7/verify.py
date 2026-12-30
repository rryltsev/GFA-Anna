"""Check locked files, source-to-export correspondence, held-out folds and PDF."""
from round7.cohort import *
import pymupdf,sys

def run():
    sources()
    prev.read()
    got={a[1] for a in sources().values()}
    orig=P('literature_request/DOI_Dmax_H15.txt').read_text(encoding='utf-8-sig').splitlines()
    assert got==set(orig[:6]) and (R/'DOI_remaining.txt').read_text().splitlines()==orig[6:]
    for name,v in js(R/'sources/source.json').items():
        with pymupdf.open(R/'sources'/name) as pdf:assert len(pdf)==v['pages']
    for folder in ['zhang/lac','zhang/jncs','magnesium','cobalt']:
        folder=R/folder
        blocks=[json.loads(line) for line in (folder/'blocks.jsonl').read_text(encoding='utf-8-sig').splitlines()]
        assert len(blocks)==len({q['id'] for q in blocks})>0
        assert (folder/'document.md').stat().st_size>100
        for q in blocks:
            if q.get('asset'):assert (folder/q['asset']).is_file()
    for key in ['design','locked','phase_inputs']:
        assert sha(R/'preflight'/(key+'.json'))==check(key)['preflight_sha256']
    verified={}
    for name in ('run_manifest.json','extension_manifest.json','round3/manifest.json','round4/manifest.json','round5/manifest.json','round6/manifest.json'):
        rec=js(name)['sha256']
        for k,h in rec.items():assert sha(k)==h,k
        verified[name]=len(rec)
    for name in ('design','locked','phase_inputs'):verified[name]=len(check(name)['sha256'])
    d=read();active=d[d.target_group];assert len(active)==205
    hist=js(R/'design.json')
    assert set(active.system)==set(hist['primary']) and set(d.system).isdisjoint(hist['excluded'])
    assert set(active.system)-set(hist['kept'])=={LA}
    assert len(active.originating_doi.unique())==13 and len(active.system.unique())==15
    assert sum(len(pairs(g)[0]) for _,g in active.groupby('system'))==970
    assert (active.low==active.high).sum()==161 and active.duplicate_group.is_unique
    assert len(tab('individual_predictions'))==6765 and active.temperature_unit.eq('C').sum()==68
    assert active.loc[active.basis=='Table1','temperature_unit'].eq('K').all()
    assert active.loc[active.system==LA,'basis'].eq('map_min').sum()==19
    for system,x in active.groupby('system'):
        assert len(x)>=5 and len(pairs(x)[0])>=3 and (x.low==x.high).any() and x.series_id.nunique()==1
    assert set(active.obs_id)-set(prev.read().obs_id)==set(active.loc[active.formula.isin(['Mg69Ni15La16','Mg57Ni26La17']),'obs_id'])
    assert not active[['previous_RF_source','previous_RF_point','previous_RF_system','screened']].any().any()
    assert 'B-Co-Ta' not in set(d.system) and 'B-Co-Ta' in hist['excluded']
    f=js(R/'folds.json');assert len(f)==45
    uu=active.set_index('obs_id')
    for j in f:
        tr=uu.loc[j['train']];te=uu.loc[j['test']]
        assert (tr.low==tr.high).all() and te.system.nunique()==1
        assert not set(te.system)&set(tr.system) and not set(te.originating_doi)&set(tr.originating_doi)
    v=js(R/'audit/current/verified.json');assert v['passed'] and not v['errors'] and v['cells']==70930
    for k,h in v['files'].items():assert sha(k)==h,k
    q=js(R/'audit/current/choices_checked.json')
    assert q['available']==q['files']['choices_all.csv']['rows']==4041
    for k,o in q['files'].items():assert sha(R/k)==o['sha256']
    assert q['files']['choices.csv']['rows']==454
    assert len(tab('phase_products'))==8 and tab('phase_products').balance_error.max()<1e-7
    assert tab('thermal_diagnostic')[['points','pairs']].sum().tolist()==[27,45]
    assert len(tab('omissions'))==253
    u=tab('omissions').query("branch=='h15'")
    assert len(u)==67 and set(u.loc[u.change.abs()>1e-9,'omitted'])=={'MoCo2B4','W3CoB6'}
    assert set(hist['primary']).isdisjoint(set(registration()['landolt_previously_screened'])|{'Cu-Ga-La','B-Co-Ta'})
    assert tab('phase_audit')['count'].sum()==5274
    rus=lambda p:pd.read_csv(R/(p+'.csv'),sep=';',decimal=',',dtype={'Dmax, мм':str,'ID':str})
    block=rus('H15_системы')
    assert block['Система'].nunique()==14 and block['Ветка'].value_counts().to_dict()=={'Полные сечения':4,'Структуры':9,'Частичные сечения':2}
    assert block.loc[block['Ветка']=='Полные сечения',['Составов','Пар']].sum().tolist()==[55,311]
    t=rus('Системы_15')
    assert set(t['Система'])==set(active.system) and len(t)==15
    assert t[['Составов','Чисел','Границ','Пар']].sum().tolist()==[205,161,44,970]
    assert t[['C H15 сечения','C H15 частичные','C H15 структуры']].count().tolist()==[4,2,9]
    assert len(rus('Таблицы_статей'))==len(tab('tables'))==36
    assert rus('Таблицы_статей')['dc, мм'].str.replace(',','.',regex=False).tolist()==tab('tables').Dmm.tolist()
    for label,ids,n0,num in [('Dmax_15',uu.index,161,205),('Пять_систем',uu.index[uu.basis!='prior'],48,79),
            ('Табличные_диаметры',uu.index[uu.basis=='Table1'],27,27),('Изменения',uu.index[uu.revision!='retained'],3,4)]:
        assert len(ids)==num
        a=rus(label).set_index('ID');assert a.index.is_unique and set(a.index)==set(ids)
        g=d.set_index('obs_id').loc[a.index];p=tab('predictions').set_index('obs_id').loc[a.index]
        assert a['Численный Dmax, мм'].count()==n0
        assert g.formula.tolist()==a['Состав, ат.%'].tolist() and g.system.tolist()==a['Система'].tolist()
        assert np.allclose(g.low.where(g.low==g.high),a['Численный Dmax, мм'],equal_nan=True)
        assert np.allclose(g.low,a['Нижняя граница, мм'].fillna(0)) and np.allclose(g.high,a['Верхняя граница, мм'].fillna(np.inf))
        assert np.array_equal(g.open_low,a['Открыта слева']) and np.array_equal(g.open_high,a['Открыта справа'])
        assert a['Источник'].str.startswith('https://').all()
        assert a['Dmax, мм'].astype(str).str.replace(',','.',regex=False).tolist()==g.Dmm.tolist()
        offset=273.15*(g.temperature_unit=='C')
        for col in ['Tg','Tx','Tm','Tl']:
            np.testing.assert_allclose(a[col+', К'],g[col]+offset,equal_nan=True)
        for col,expect in [('Tx−Tg, К',g.Tx-g.Tg),('ΔTx в статье, К',g.delta_printed),
                ('Tg/Tl',(g.Tg+offset)/(g.Tl+offset)),('Tx/(Tg+Tl)',(g.Tx+offset)/(g.Tg+g.Tl+2*offset))]:
            np.testing.assert_allclose(a[col],expect,equal_nan=True,rtol=1e-8,atol=1e-9)
        for k,col in [('W','W'),('negP','−P'),('H','H'),('RF','RF log10(мм)')]:
            if col in a:assert np.allclose(p[k],a[col],rtol=1e-8,atol=1e-9)
        for name,col in [('h15','H15 сечения'),('structural','H15 структуры'),('partial','H15 частичные')]:
            h=tab(name+'/predictions').query("mode=='core'").set_index('obs_id').reindex(a.index)
            assert np.allclose(h.H15,a[col],rtol=1e-8,atol=1e-9,equal_nan=True)
    g=active[active.system==LA];X=g[['x1','x2','x3']].to_numpy()*100
    i,j=pairs(g)
    assert len(i)==6 and set(g.formula.iloc[i])=={'La65Al25C10','La67.5Al22.5C10'} and len(set(j))==3
    lh=tab('structural/predictions').query("system=='Al-C-La' and mode=='core'").set_index('obs_id').loc[g.obs_id]
    for m,expected in [('W',40.082009319),('H',35.72649254),('H15',38.501755926)]:
        assert np.allclose(lh[m],X[:,1]-expected,atol=1e-6,rtol=0)
    assert (lh.negP.iloc[j].to_numpy()>lh.negP.iloc[i].to_numpy()).all()
    mg=tab('predictions').query("system=='La-Mg-Ni'").set_index('obs_id')
    mg['H15']=tab('h15/predictions').query("system=='La-Mg-Ni' and mode=='core'").set_index('obs_id').H15
    for method in ['W','H','negP','H15','RF']:
        ranking=mg.sort_values(method,ascending=False).formula.tolist()
        assert ranking[:2]==['Mg50Ni30La20','Mg57Ni26La17']
        assert ranking.index('Mg60Ni23.6La16.4')+1==(4 if method=='RF' else 3)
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
    with pymupdf.open(R/'Dmax_H15_7.pdf') as pdf:
        assert len(pdf)==len(pdf.get_toc())==5
        assert sum(len(p.get_links()) for p in pdf)==6
        assert {l['uri'].removeprefix('https://doi.org/') for p in pdf for l in p.get_links()}==got
        for pg in pdf:
            assert '\ufffd' not in pg.get_text()
            assert all(0<=w[0]<w[2]<=pg.rect.width and 0<=w[1]<w[3]<=pg.rect.height for w in pg.get_text('words'))
    manifest=R/'manifest.json'
    if '--record' in sys.argv:
        assert not manifest.exists()
        files=[k for k in sorted(R.rglob('*')) if k.is_file() and not set(k.parts)&{'cache','__pycache__'} and k!=manifest]
        write(manifest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
            software=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,pymupdf=pymupdf.VersionBind),
            verified=verified,target=dict(systems=15,sources=13,rows=205,numerical=161,bounds=44,pairs=970,supplied=6,source_pages=32),
            phase_branches=dict(full=4,reference=9,partial=2,omissions=253),checks=dict(dmax=70930,phases=5274,choices=4041),
            excluded=['cache','__pycache__','manifest.json'],sha256={k.as_posix():sha(k) for k in files}))
    print('OK',verified,'15/205/970','folds 45','phase removals 253','5 pages 6 links')
    if '--preflight' not in sys.argv:
        hashes=js(manifest)['sha256']
        for k,h in hashes.items():assert sha(k)==h,k
        print('Manifest verified',len(hashes))
if __name__=='__main__':run()



