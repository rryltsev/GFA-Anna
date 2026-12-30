"""Flat exports for Russian locale. Keep the original signs and raw composition."""
from expansion.cohort import *
from gfa_bench.metrics import pairs,win
import importlib.metadata as meta,platform
def export():
    z=read()
    d=z[z.collection.isin(['baseline','primary','bounds'])].copy()
    assert (d.system.nunique(),len(d),d.originating_doi.nunique())==(20,224,15)
    s=pd.read_csv(R/'systems.csv');s=s[s.system.isin(d.system)].sort_values('system').copy()
    assert s.pairs.sum()==1013
    q=pd.read_csv(R/'series_metrics.csv')
    for m in ['W','negP','H']:
        s['hit_'+m]=s.system.map(q[q.method==m].set_index('system').hit2)
    s['entropy']=s.system.map(q[q.method=='entropy'].set_index('system').C)
    s['block']=s.kind.map(dict(baseline='Ранее учтена',primary='Добавлена',bounds='Добавлена, только границы'))
    s['history']=s.original_RF.map({True:'Да',False:'Нет'})
    def loc_csv(path,t,cols):
        f=t[list(cols)].rename(columns=cols)
        f.to_csv(path,sep=';',decimal=',',encoding='utf-8-sig',index=False,float_format='%.8g')
        assert len(pd.read_csv(path,sep=';',decimal=','))==len(f)
    loc_csv(R/'20_систем.csv',s,dict(system='Система',block='Группа',n='Составов',exact='Точечных значений',pairs='Пар',W='C W',negP='C для −P',difference='ΔC W минус (−P)',H='C H',A0='C A₀',entropy='C идеальной энтропии',RF='C RF',hit_W='Лидер за 2 W',hit_negP='Лидер за 2 для −P',hit_H='Лидер за 2 H',history='Химия ранее в RF',old_samples='Составов ранее в RF',origin='Идентификатор источника'))
    ph=pd.read_parquet(R/'scores.parquet')
    d=d.join(ph[['W','negP','H','A0','entropy']],on='obs_id').join(pd.read_parquet(R/'ml.parquet')[['RF']],on='obs_id')
    for i in range(1,4):
        d['e'+str(i)]=d.system.str.split('-').str[i-1]
        d['fraction'+str(i)]=d['x'+str(i)]*100
    d['control']=d.previous_RF_point.map({True:'Да',False:'Нет'})
    d['origin_link']=d.doi.map(lambda x:'https://patents.google.com/patent/'+x+'/en' if x.startswith('US') else 'https://doi.org/'+x)
    loc_csv(R/'224_состава.csv',d.sort_values(['system','source']),dict(system='Система',formula='Номинальный состав',Dmm='Dmax или граница, мм',sum_raw='Исходная сумма, ат.%',e1='Элемент 1',fraction1='Доля 1, ат.%',e2='Элемент 2',fraction2='Доля 2, ат.%',e3='Элемент 3',fraction3='Доля 3, ат.%',W='Балл W',negP='Балл для −P',H='Балл H',A0='Балл A₀',entropy='Энтропия',RF='RF логарифм диаметра',method='Протокол',control='Состав ранее в RF',doi='Источник',page='Страница или номер статьи',location='Позиция',file='Локальный оригинал',origin_link='Ссылка',obs_id='ID измерения'))
    p=P('branch_H/results')
    a=pd.read_csv(p/'series.csv')
    b=a[a['mode']=='core'].pivot(index='system',columns='method',values='C').reset_index()
    assert len(b)==6
    b['diff']=b.H15-b.H
    b=b.merge(pd.read_csv('branch_H/phases/allowlist.csv'),on='system').merge(s[['system','n','pairs']],on='system')
    loc_csv(p/'6_систем.csv',b,dict(system='Система',n='Составов',pairs='Пар',binary_core='Бинарных соединений',ternary_core='Тройных соединений',H='C H',H15='C H15',diff='ΔC H15 минус H',HE='C HE',HE15='C HE15',W='C W',W10='C W10',reference='Источник фаз',caution='Ограничения'))
    # One row per comparison, using the raw interval algebra for the two targets.
    v=pd.read_csv(p/'predictions.csv',float_precision='round_trip')
    rows=[]
    for md,y in v.groupby('mode'):
        for system,g in y.groupby('system'):
            gg=z.set_index('obs_id').loc[g.obs_id]
            i,j=pairs(gg)
            for key in ['H','HE','HE15','H15','W','W10','C0peaks','negP']:
                xx=g[key].to_numpy()
                diff=xx[j]-xx[i]
                C=np.where(abs(diff)<=1e-9,.5,diff>0)
                ref=a[(a['mode']==md)&(a.system==system)&(a.method==key)]
                assert len(ref)==1 and abs(C.mean()-ref.C.iat[0])<1e-10
                for l,r,c in zip(i,j,C):rows.append(dict(mode=md,system=system,method=key,lower=g.formula.iloc[l],upper=g.formula.iloc[r],credit=c))
    save(rows,p/'pairs.csv')
    assert js(R/'audit/audit.json')['issues']==[]
    manifest=js('run_manifest.json')
    assert all(P(k).exists() and sha(k)==h for k,h in manifest['sha256'].items())
    write(R/'local_environment.json',dict(python=platform.python_version(),packages={k:meta.version(k) for k in ['numpy','pandas','pyarrow','scipy','scikit-learn','matplotlib','reportlab','PyMuPDF','joblib']}))
    print('exports OK, old digests',len(manifest['sha256']),'phase pair credits',len(rows))
def stamp():
    files=sorted(p for root in [R,P('branch_H')] for p in root.rglob('*') if p.is_file() and not {'cache','__pycache__'}.intersection(p.parts))
    files.extend([P('Результаты_продолжения.md'),P('run_manifest.json')])
    write('extension_manifest.json',dict(original='run_manifest.json',excludes=['expansion/cache','__pycache__','tmp'],sha256={p.as_posix():sha(p) for p in files}))
    print(len(files),'checksums')
if __name__=='__main__':
    import sys
    stamp() if '--stamp' in sys.argv else export()
