"""Read-only checks by default. --record creates the first manifest once."""
from round4.cohort import *
from round4.export import tab
import sys
import pymupdf

def run():
    manifests={}
    for base in ('design','locked','phase_inputs'):
        assert sha(R/(base+'.json'))==(R/(base+'.sha256')).read_text().strip()
    for name in ('run_manifest.json','extension_manifest.json','round3/manifest.json','round4/design.json','round4/locked.json','round4/phase_inputs.json'):
        a=js(name)['sha256']
        for k,v in a.items():assert sha(k)==v,k
        manifests[name]=len(a)
    obs=read()
    assert obs.obs_id.is_unique and obs.duplicate_group.is_unique and len(obs)==378
    verify_readings(obs)
    a=tab('light/Yb_read1').set_index('row').rename(columns={'D':'Dmm'})
    b=tab('early/Yb_reader2').set_index('row')
    assert len(a)==len(b)==17 and a.index.is_unique and a.index.equals(b.index)
    assert [f'Yb{r.Yb:g}Zn{r.Zn:g}Mg{r.Mg:g}' for r in a.itertuples()]==b.formula.to_list()
    for k in ('Dmm','Tg','Tx','Tm','Tl'):assert np.allclose(a[k],b[k],equal_nan=True)
    pd.testing.assert_frame_equal(tab('transition/wang_first'),tab('early/Wang_reader2'),check_dtype=False)
    v=js(R/'audit/current/verified.json')
    assert v['passed'] and not v['errors'] and v['cells']==55114
    for k,h in v['files'].items():assert sha(k)==h,k
    a=tab('systems');m=js(R/'locked.json');mask=set(js(R/'design.json')['excluded'])
    assert (len(a),a.n.sum(),a.pairs.sum(),len(mask))==(26,378,2832,152)
    t=a[a.target_group]
    assert (len(t),t.origin.nunique(),t.n.sum(),t.exact.sum(),t.pairs.sum())==(15,13,185,161,967)
    assert (set(a.system)-mask)==set(m['novel'])==set(t.system)|{'B-Fe-Y'}
    assert set(t.system)==set(m['target']) and set(m['additional'])=={'B-Co-Ta','Mg-Yb-Zn'}
    assert not t[['original_RF','screened','old_samples','old_ref']].any().any()
    for s,g in obs.groupby('system'):assert len(pairs(g)[0])==a.set_index('system').loc[s,'pairs']
    csvru=lambda k:pd.read_csv(R/(k+'.csv'),sep=';',decimal=',')
    e=csvru('Dmax_15_Landolt')
    assert e.ID.is_unique and set(e.ID)==set(obs.obs_id[obs.system.isin(t.system)]) and e['Численный Dmax, мм'].count()==161
    o=obs.set_index('obs_id').loc[e.ID]
    assert o.formula.tolist()==e['Состав, ат.%'].tolist() and o.system.tolist()==e['Система'].tolist()
    assert np.allclose(o.low,e['Нижняя граница, мм'].fillna(0))
    assert np.allclose(o.high,e['Верхняя граница, мм'].fillna(np.inf))
    assert np.allclose(o.low.where(o.low==o.high),e['Численный Dmax, мм'],equal_nan=True)
    assert e['Первоисточник'].str.startswith('https://').all()
    base=tab('predictions').set_index('obs_id').loc[e.ID]
    for k,col in [('W','W'),('negP','−P'),('H','H')]:
        assert np.allclose(base[k],e[col],rtol=1e-8,atol=1e-9)
    assert np.array_equal(o.open_low,e['Открыта слева']) and np.array_equal(o.open_high,e['Открыта справа'])
    assert (csvru('Отбор_26')['Отбор']=='входит').sum()==15
    u=tab('exact_only').query('admit')
    assert (len(u),u.n.sum(),u.pairs.sum())==(13,152,700)
    phases=tab('phases/checks')
    assert len(phases)==108 and phases.validated.all()
    h=csvru('H15_системы');assert len(h)==26 and h['Система'].nunique()==24
    assert h[h['Входит в 15']=='да']['Система'].nunique()==14
    for k,title,ns in [('h15','H15 сечения',5),('structural','H15 структуры',8),('partial','H15 частичные данные',2)]:
        f=tab(k+'/predictions')
        q=f[(f['mode']=='core')&f.system.isin(t.system)]
        assert q.system.nunique()==ns and set(q.obs_id)==set(e.ID[e[title].notna()])
        assert np.allclose(q.H15,e.set_index('ID').loc[q.obs_id,title])
    r=tab('restricted/training')
    assert len(r)==45 and set(r.test)==set(t.system) and r.train_rows.min()==132 and r.train_rows.max()==157
    with pymupdf.open(R/'Dmax_Landolt_H15.pdf') as pdf:
        assert len(pdf)==len(pdf.get_toc())==6 and sum(len(pg.get_links()) for pg in pdf)==6
        for pg in pdf:
            assert '\ufffd' not in pg.get_text()
            assert all(0<=w[0]<w[2]<=pg.rect.width and 0<=w[1]<w[3]<=pg.rect.height for w in pg.get_text('words'))
    manifest=R/'manifest.json'
    if '--record' in sys.argv:
        assert not manifest.exists()
        files=[k for k in sorted(R.rglob('*')) if k.is_file() and not set(k.parts)&{'cache','__pycache__'} and k!=manifest]
        write(manifest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
                    inspected=manifests,audit_cells=v['cells'],target=dict(systems=15,sources=13,rows=185,reported=161,pairs=967),
                    phase_tests=108,excluded=['cache','__pycache__','manifest.json'],sha256={k.as_posix():sha(k) for k in files}))
    print('Verified',manifests,'audit',v['cells'],'PDF 6 pages, 6 links',flush=True)
    if '--preflight' not in sys.argv:
        hashes=js(manifest)['sha256']
        for k,h in hashes.items():assert sha(k)==h,k
        print('Manifest verified',len(hashes))
if __name__=='__main__':run()

