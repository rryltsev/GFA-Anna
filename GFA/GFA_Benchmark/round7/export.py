"""Human-readable, UTF-8 exports and full per-pair changes."""
from round7.score import *
from round7.phasefit import FILES,verify
def rus(a,f):
    a.to_csv(R/(f+'.csv'),sep=';',decimal=',',float_format='%.10g',index=False,encoding='utf-8-sig')
def url(k):
    return 'https://doi.org/'+k if k.startswith('10.') else 'https://patents.google.com/patent/'+k.upper()
def allchoices(d,p):
    rows=[]
    for k,x in variants7(d).items():
        for s,g in x.groupby('system'):
            methods=tab_methods.get((k,s))
            v=p.loc[g.obs_id]
            lead,known,_=_leaders(g)
            for method in methods:
                z=v[method].to_numpy()
                assert np.isfinite(z).all()
                hi,eq,n=take(z,2)
                rows.append(dict(subset=k,system=s,method=method,known=known,
                  leaders_or_candidates=' | '.join(sorted(g.formula[lead])),fixed=' | '.join(sorted(g.formula[hi])),
                  choose=n,tied_pool=' | '.join(sorted(g.formula[eq]))))
    key=['subset','system','method']
    out=pd.DataFrame(rows).merge(metrics[key+['hit2','hit2_lower','hit2_upper']],on=key,validate='one_to_one')
    assert len(out)==len(metrics)
    save(out,R/'choices_all.csv')
from gfa_bench.phys_grid import _leaders
metrics=tab('series_metrics')
tab_methods=metrics.groupby(['subset','system']).method.apply(list).to_dict()
def run():
    d=read();verify();p=tab('predictions').set_index('obs_id')
    allchoices(d,p)
    data=d[d.tier!='sensitivity'].sort_values('system',kind='stable').reset_index(drop=True).join(p[['W','negP','H','RF']],on='obs_id')
    changes=[];effects=[]
    names={'h15':'Полные сечения','structural':'Структуры','partial':'Частичные сечения'}
    for folder,(_,allow) in FILES.items():
        raw=tab(folder+'/predictions');inv=pd.read_csv(allow).set_index('system')
        v=raw[raw['mode']=='core'].set_index('obs_id')
        data=data.join(v.H15.rename(folder),on='obs_id')
        b=tab(folder+'/balances')
        for (mo,s),q in raw.groupby(['mode','system']):
            meta=inv.loc[s];g=data[data.system==s]
            z=q.set_index('obs_id').loc[g.obs_id];i,j=pairs(g)
            def scores(k):
                h=z[k].to_numpy();di=h[j]-h[i]
                return np.where(di>1e-9,1.,np.where(di< -1e-9,0.,.5))
            x,y=scores('H'),scores('H15');diff=y-x
            sh=b[(b['mode']==mo)&(b.system==s)&(b.method=='H15')]
            effects.append(dict(folder=folder,mode=mo,system=s,target=g.target_group.iat[0],binary=meta.binary_core,
                ternary=meta.ternary_core,extra=meta.extra,n=len(g),pairs=len(i),H=x.mean(),H15=y.mean(),delta=diff.mean(),
                better=(diff>0).sum(),worse=(diff<0).sum(),max_shift=sh.shift_TV.max(),ref=meta.reference,note=meta.caution))
            for u,l,r in zip(range(len(i)),i,j):
                a=g.iloc[l];w=g.iloc[r]
                changes.append(dict(folder=folder,mode=mo,system=s,smaller=a.formula,larger=w.formula,d1=a.Dmm,d2=w.Dmm,
                                    h=x[u],h15=y[u],delta=diff[u]))
    save(changes,R/'phase_pairs.csv');save(effects,R/'phase_effects.csv')
    f=pd.DataFrame(effects);g=f[f['mode']=='core'].copy().drop(columns='mode')
    flags={True:'да',False:'нет'}
    g.folder=g.folder.map(names);g.target=g.target.map(flags);g.delta*=100
    g.columns=['Ветка','Система','Входит в 15','Двойные','Тройные','Доп. точки','Составов','Пар','C H','C H15','ΔC, п. п.','Пар улучшено','Пар ухудшено','Макс. сдвиг, ат.%','Источник фаз','Ограничения']
    rus(g,'H15_системы')
    data['note']=data.system.map({
       'Mg-Yb-Zn':'Состояние образцов проверено выборочно. В патенте есть общий порог 50 % аморфной фазы.',
       'Al-Co-Ho':'Только инжекция, 10 мм при литье наклоном отдельно','B-Co-Er':'Для неудач координаты считаны с рисунка'})
    data['published']=data.low.where(data.low==data.high);data['link']=data.doi.map(url)
    data['max_d']=data.high.where(np.isfinite(data.high));data['min_d']=data.low.where(data.low>0)
    data['higher']=data.previous_RF_superset.map(flags)
    data['record']=data.Dmm.str.replace(',', '; ',regex=False).str.replace('.',',',regex=False)

    data['comment']=data.note.fillna('')
    flags0={'Co64Mo22B14':'При 2 мм есть следы кристаллов по ПЭМ, рис. 2',
         'Co63W21B16':'В тексте связан с рис. 4, в подписи к рисунку другой состав',
         'Co56W28B16':'Указан в подписи к рис. 4, в тексте другой состав',
         'Co66W19B15':'За основу взяты рис. 1а, 3 и табл. 1, опечатка в подписи линии на рис. 1b',
         'La65Al25C10':'Ранее условная точка. Подтверждена табл. 1 первого источника',
         'La67.5Al22.5C10':'Раньше нижняя граница. В табл. 1 прямо 2 мм',
         'Mg57Ni26La17':'Ранее не включён. Табл. 1, №8 и рис. 2',
         'Mg69Ni15La16':'Верхний предел из табл. 1, №6. Результат при 0,5 мм неизвестен'}
    for k,w in flags0.items():data.loc[data.formula==k,'comment']=w
    data['out_range']=data.formula.isin(set(tab('cobalt/observations_checked').query("in_method_range==False").formula))
    assert sum(data.out_range)==8
    data.loc[data.out_range,'comment']+=' За пределами диапазона в методике.'
    data['computed']=data.Tx-data.Tg
    wrong=data.delta_printed.notna()&(data.delta_printed!=data.computed)
    data.loc[wrong,'comment']+=' В таблице ΔTx расходится с Tx−Tg.'
    data['local']=data.basis!='prior'
    data['quality']=data.basis.map({'map_min':'нижняя граница по рис. 1','Table1':'число из таблицы 1','Table1_upper':'верхняя граница из таблицы 1','dc_map':'карта dc, рис. 1а','prior':'без изменений'})
    data['label']=data.revision.map({'retained':'сохранено','dc_confirmed_in_T1':'снята оговорка','bound_to_dc':'граница заменена числом','added':'новая запись'})
    data['old']=data.old_Dmm.str.replace(',', '; ',regex=False).str.replace('.',',',regex=False)
    # Keep the acquired units in observations.csv. Export absolute temperatures in K.
    cols_T=['Tg','Tx','Tm','Tl']
    assert data.loc[data[cols_T].notna().any(axis=1),'temperature_unit'].isin(['C','K']).all()
    celsius=data.temperature_unit.eq('C')
    data.loc[celsius,cols_T]=data.loc[celsius,cols_T]+273.15
    data['original_unit']=data.temperature_unit.replace({'C':'°C'})
    data['r1']=data.computed/data.Tg
    data['r2']=data.Tg/data.Tl
    data['r3']=data.Tx/(data.Tg+data.Tl)
    data['thermal']=data.thermal_ref.fillna('')
    data.loc[data.basis.str.startswith('Table1'),'thermal']='Table 1'
    data['ordered']=data.out_range.map(flags)
    cols=['system','formula','record','published','min_d','max_d','open_low','open_high','Dc_uncertainty_mm','quality','old','label','Tg','Tx','Tm','Tl','delta_printed','computed','r2','r3','thermal','file','pdf_page','page','location','link','method','higher','W','negP','H','h15','structural','partial','RF','comment','obs_id']
    q=data[cols].copy()
    q.columns=['Система','Состав, ат.%','Dmax, мм','Численный Dmax, мм','Нижняя граница, мм','Верхняя граница, мм','Открыта слева','Открыта справа','±D, мм','Основание','Раньше, мм','Состояние','Tg, К','Tx, К','Tm, К','Tl, К','ΔTx в статье, К','Tx−Tg, К','Tg/Tl','Tx/(Tg+Tl)','Источник температур','Файл','Страница PDF из загрузки','Страница статьи','Локатор','Источник','Метод','Входит в сложный сплав прежней RF','W','−P','H','H15 сечения','H15 структуры','H15 частичные','RF log10(мм)','Оговорки','ID']
    q.insert(q.columns.get_loc('Tg, К'),'Исходная единица T',data.original_unit)
    rus(q,'Dmax_15')
    rus(q[data.local],'Пять_систем')
    rus(q[data.label!='сохранено'],'Изменения')
    rus(q[data.basis=='Table1'],'Табличные_диаметры')
    raw=tab('tables');raw['source']=raw.paper.map({k:v[0] for k,v in sources().items()})
    raw['delta_checked']=raw.Tx-raw.Tg
    raw.Dmm=raw.Dmm.str.replace('.',',',regex=False)
    raw['status']=raw.status.map(dict(rod='число в основном ряду',upper='только верхняя граница',ribbon='оценка через ленту',quaternary='четверной',duplicate='контроль, уже учтено'))
    raw.columns=['Статья','Страница PDF','Страница статьи','Строка или код','Состав','dc, мм','Tg, К','Tx, К','Tm, К','Tl, К','ΔTx из статьи, К','Статус','Файл','Tx−Tg, К']
    rus(raw,'Таблицы_статей')
    f=tab('series_metrics').query("subset=='target'").pivot(index='system',columns='method',values='C')
    z=tab('phase_effects').query("mode=='core'").pivot(index='system',columns='folder',values='H15')
    t=tab('coverage').set_index('system')
    t['link']=t.origin.map(url);t['bounds']=t.n-t.exact
    v=t[['n','exact','bounds','pairs']].join(f[['W','negP','H','RF']]).join(z[['h15','structural','partial']]).join(t.link).reset_index()
    v.columns=['Система','Составов','Чисел','Границ','Пар','C W','C −P','C H','C RF','C H15 сечения','C H15 структуры','C H15 частичные','Источник']
    rus(v,'Системы_15')
    print(len(q),'observations',len(q[data.local]),'verified',sum(data.basis=='Table1'),'numerical table rows')
if __name__=='__main__':run()
