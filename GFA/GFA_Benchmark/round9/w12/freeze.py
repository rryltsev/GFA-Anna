"""Two independent input manifests before the local rerun. Never writes to rounds 1–8."""
from round8.strict import P,R,prev,data,historic,lock,sha,js,write,parse,key,normalize
import pandas as pd,numpy as np,sys,datetime
from round9.w12.rescan import rd
D=P('round9/w12');W=D.parent
def seal(title,spec,paths,tables,record):
    p=D/(title+'.json');h=p.with_suffix('.sha256')
    if record:
        assert not p.exists() and not h.exists()
        for n,t in tables.items():
            t.to_csv(D/n,encoding='utf-8-sig',index=False,sep=';')
        paths+=list(D/n for n in tables)
        write(p,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),spec=spec,sha256={f.as_posix():sha(f)for f in sorted(set(paths))}))
        h.write_text(sha(p),encoding='ascii')
    assert sha(p)==h.read_text()
    assert js(p)['spec']==spec
    for f,v in js(p)['sha256'].items():assert sha(f)==v,f
    for n,t in tables.items():pd.testing.assert_frame_equal(rd(D/n,';'),t.reset_index(drop=True).astype(str))
def main(record=False):
    lock()
    g,_=data();assert len(g)==120 and g.system.nunique()==9 and g.originating_doi.nunique()==7
    assert g.duplicate_group.is_unique and g.low.gt(0).all() and g.geometry.eq('rod').all()
    reg=js(prev/'h15/inputs.json')
    hm=js(prev/'h15/models.json')
    assert set(reg['systems'])&set(g.system)=={'B-Co-W'}
    assert len(set((R/'mining/excluded.txt').read_text().splitlines()))==762
    assert set(g.obs_id)==set(rd(R/'observations.csv').obs_id)
    cols=['obs_id','system','formula','x1','x2','x3','low','units','method','geometry','series_id','source','originating_doi','location','duplicate_group']
    strikes=g[cols].copy()
    for c in ['x1','x2','x3','low']:strikes[c]=strikes[c].map(lambda a:'%.16g'%a)
    rows=[]
    phase={
    'Ag-Mg-Yb':(4,'структуры','Уточнение Ag1,053Mg0,947Yb и бинарных сторон. Общая температура треугольника не установлена.'),
    'Al-C-La':(8,'фрагмент','При 572 °C только угол Al. XRD после 800 K, 600 с даёт продукты кристаллизации.'),
    'Al-Co-Ho':(5,'структуры','Проверки соединений и богатого Ho угла при 600 °C. Нужны пределы растворов.'),
    'B-Co-W':(0,'допуск','Номинальное сечение 1273 K, Takagi 1998, рис. 1, DOI 10.2497/jjspm.45.507. Общая сторона B–Co взята из исходного списка.'),
    'Ca-Mg-Pd':(7,'термические данные','Реконструкция ликвидуса и бинарные грани. Нет единой тройной изотермы.'),
    'Ce-Cu-Ga':(2,'фрагмент','500 °C до 1/3 Ce. 600 °C и 800 °C проверены раздельно для одной линии раствора.'),
    'Cu-Mg-Yb':(3,'фрагмент','400 °C, составы τ и границы охвата требуют полного первоисточника.'),
    'Mg-Pd-Yb':(4,'структуры','Проверены бинарные стороны. Тройные области при одной температуре не подтверждены.'),
    'Mg-Yb-Zn':(6,'фрагмент','Кристаллографические и расчётные сведения отделены от экспериментальной карты.')}
    refs=[]
    for s,z in g.groupby('system'):
        assert z.originating_doi.nunique()==z.series_id.nunique()==z.method.nunique()==1
        y=z.low.values;count=int((y[:,None]<y).sum())
        w,status,why=phase[s];ref=f'round9/w{w:02}/phase/notes.md' if w else 'round5/phases/allowlist.csv'
        refs.append(P(ref))
        rows.append([s,len(z),count,z.originating_doi.iloc[0],z.method.iloc[0],status,why,ref])
    a=pd.DataFrame(rows,columns=['Система','Dmax','Пар','Источник','Метод','Статус H15','Основание','Проверка'])
    assert a['Пар'].sum()==641 and len(a[a['Статус H15']=='допуск'])==1
    rsv=[R/'Резерв.csv',W/'Резерв_01.csv']+[W/f'w{i:02}/Резерв_{i:02}.csv'for i in range(2,13)]
    tests=rd(D/'Отбор_01–12.csv',';')
    assert tests['Допуск'].eq('нет').all()
    dpaths=[D/'freeze.py',R/'protocol.json',R/'protocol.sha256',R/'mining/excluded.txt',R/'observations.csv',R/'folds.json',R/'strict.py',prev/'design.json',prev/'models.json',prev/'scores.parquet',prev/'observations.csv',P('gfa_bench/metrics.py'),P('gfa_bench/ml.py'),P('gfa_bench/physics.py'),D/'Отбор_01–12.csv',D/'uploads.json',D/'secondary.csv',W/'w11/lanthanides/sm_primary.csv']+rsv
    dpaths+=[P(v) for _,v,_ in js(D/'uploads.json')['same_as_project']]
    seal('lock_Dmax',dict(selection='Round 8 fixed. Positive critical diameter, rod, same source and protocol. 5+ distinct compositions, 3+ unequal pairs. All historical exclusions and their D06 subsets remain. No promotion of bounds, samples, proxy diameters or secondary conflicts.',systems=9,points=120,pairs=641,sources=7,new=0,missing=6,RF='Retrospective, no overlap of system or article, three seeds, round8 folds unchanged.'),dpaths,{'Dmax_fixed.csv':strikes},record)
    pts=[]
    for kind,m in hm.items():
        model=m['B-Co-W'];v=np.array(model['phases']);names=model['phase_names']
        assert v.shape==(len(names),3) and np.allclose(v.sum(1),1,atol=1e-10,rtol=0) and v.min()>=0
        assert len(set(map(tuple,v.round(9))))==len(names)
        if kind=='core':assert len(names)==15
        for n,x in zip(names,v):pts.append([kind,n,*['%.16g'%t for t in x]])
    t=pd.DataFrame(pts,columns=['Набор','Фаза','B','Co','W'])
    hpaths=refs+[D/'freeze.py',D/'design.json',D/'Ce_certificate.csv',D/'Ce_temperatures.csv',D/'Nd_773.csv',D/'La_x0.csv',R/'phase_points.csv',R/'structure_protocol.json',R/'observations.csv',prev/'phase_inputs.json',prev/'h15/inputs.json',P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py'),D/'phase/Ce_segment600.csv',D/'phase/Ce_segment.csv',D/'phase/requests.csv']
    hpaths+=[prev/name/'models.json' for name in ['h15','structural','partial']]
    hpaths+=list(map(P,js(prev/'phase_inputs.json')['sha256']))
    seal('lock_H15',dict(included=['B-Co-W'],temperature_K=1273,geometry='reviewed_nominal',observations=17,f=.15,selection='No new reviewed sections among the nine. Keep all incomplete maps, structural replacements, line segments, thermal, reserve and calculated information separate. Compare H and H15 on the same 17 R8 points only in the main test.'),hpaths,{'Системы_12.csv':a,'B-Co-W_fixed.csv':t},record)
    print('Two input locks validated. 120 strict rods, nine chemistries, seven independent references. H15 = B-Co-W only.')
if __name__=='__main__':main('--seal'in sys.argv)
