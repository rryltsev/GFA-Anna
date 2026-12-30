"""Verify the immutable inputs, reader agreement, checksums and local deliverables."""
from round3.cohort import *
import sys
import pymupdf
def main():
    d=read()
    assert len(d)==356 and d.duplicate_group.is_unique
    verified={}
    for name in ['run_manifest.json','extension_manifest.json','round3/locked.json']:
        m=js(name)['sha256']
        for k,v in m.items():
            assert sha(k)==v,k
        verified[name]=len(m)
    assert sha(R/'design.json')==(R/'design.sha256').read_text()
    f=pd.read_csv(R/'light/FeBY_reader1.csv');g=pd.read_csv(R/'early/FeBY_reader2.csv')
    assert len(f)==len(g)==107
    assert set(zip(f.figure,f.Fe,f.Y,f.B,f.symbol.str.lower()))==set(zip(g.fig,g.Fe,g.Y,g.B,g.symbol))
    f=pd.read_csv(R/'light/Ho_reader1.csv');g=pd.read_csv(R/'early/Ho_reader2.csv')
    assert len(f)==len(g)==18
    assert set(zip(f.formula,f.D_fig1,f.D_injected))==set(zip(g.formula,g.diameter_fig1,g.injection))
    f=pd.read_csv(R/'transition/er_raw.csv');g=pd.read_csv(R/'early/Er_reader2.csv')
    assert len(f)==len(g)==21 and (f.Dmm==g.Dmm).all()
    assert np.array_equal(np.round(f[['Co','Er','B']].values*2)/2,g[['Co_grid','Er_grid','B_grid']].values)
    v=js(R/'audit/current/verified.json')
    assert v['passed'] and not v['errors'] and v['cells']==6003
    assert pd.read_csv(R/'phases/checks.csv').validated.all()
    for k,n,sy in [('Dmax_15',183,15),('Dmax_16',273,16),('H15_системы',18,18)]:
        a=pd.read_csv(R/(k+'.csv'),sep=';',decimal=',')
        assert len(a)==n and a['Система'].nunique()==sy
        if k.startswith('Dmax'):
            assert a['Точный Dmax, мм'].count()==159
            assert a.ID.is_unique and set(a.ID)<=set(d.obs_id[~d.previous_RF_system])
            yy=d.set_index('obs_id').loc[a.ID]
            assert (yy.formula.to_numpy()==a['Состав, ат.%']).all()
            assert np.allclose(yy.low,a['Нижняя граница, мм'].fillna(0))
            assert np.allclose(yy.high,a['Верхняя граница, мм'].fillna(np.inf))
    with pymupdf.open(R/'Dmax_H15.pdf') as doc:
        assert len(doc)==7 and len(doc.get_toc())==7 and sum(len(p.get_links()) for p in doc)==12
        for p in doc:
            assert '\ufffd' not in p.get_text() and all(0<=w[0]<w[2]<=p.rect.width and 0<=w[1]<w[3]<=p.rect.height for w in p.get_text('words'))
    manifest=R/'manifest.json'
    if '--record' in sys.argv:
        assert not manifest.exists()
        files=[k for k in sorted(R.rglob('*')) if k.is_file() and not set(k.parts)&{'cache','__pycache__'}]
        write(manifest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
              inspected=verified,audit_cells=v['cells'],excluded=['cache','__pycache__','manifest.json'],
              sha256={k.as_posix():sha(k) for k in files}))
    m=js(manifest)['sha256']
    for k,h in m.items():assert sha(k)==h,k
    print('OK',verified,'output files',len(m),'PDF pages 7, links 12','independent audit',v['cells'])
if __name__=='__main__':main()
