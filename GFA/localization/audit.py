"""Условия и ответы открываются на этапе оценки."""
from common import BASE, MG_DOI, ELEMENTS, XYZ, read, save, np, pd, list_at
SOURCES={
 'Ni':('10.1016/j.jallcom.2011.11.073','Литьё в медную форму','Цилиндры Ø2–18 мм, длина 40 мм',
       'Структура по XRD (Cu Kα) и ПЭМ, количественный порог неизвестен','Максимумы и условия по Li. Числа из табл. 2.3.1. Ленты исключены.'),
 'Co':('10.1016/j.jnoncrysol.2018.02.030','Всасывание в водоохлаждаемую медную форму',
       'Стержни Ø2–8 мм, Al 16 ат. %','XRD стержней, порог неизвестен',
       'Максимумы и условия по Yu. Табл. 2.3.2 [306]. Диапазон отобран по пластинам, их толщины исключены.'),
 'Wada':('10.1557/jmr.2009.0348','Обычное литьё в медную форму по описанию Yu',
       'Цилиндр Ø18 мм','Неизвестен по доступной аннотации','Другая работа, только отдельная проверка d.'),
 'Cu':('10.1179/143307511X13109310554562','Литьё с наклоном формы (tilt mould casting)',
       'Стержни, Al 8 ат. %','Неизвестен по доступной аннотации',
       'Аннотация Zhou подтверждает 18 мм и диапазон x=35–65. Полный ряд не верифицирован.'),
 'Mg':(MG_DOI,'Литьё в коническую медную форму','Конус Ø4–12 мм',
       'XRD поперечных сечений на разных диаметрах, порог неизвестен',
       'MDF по DOI Soubeyroux, индекс с нуля. Максимум 9 мм и условия подтверждены по статье.')}
def audit():
    c=read('candidate_list.csv')
    y=read('data/observations.csv')
    assert len(y)==45 and y.id.is_unique and (y.relation=='lt').sum()==10
    raw=pd.read_parquet(BASE/'cache/mdf.parquet',columns=['Composition','Reference','Dmax_[mm]'])
    mg=[]
    for p in c[c.system=='Mg'].itertuples():
        idx=int(p.id[2:])
        q=raw.iloc[idx]
        assert q.Reference.strip().lower()==MG_DOI and q.Composition==p.formula
        mg.append(dict(id=p.id,relation='eq',mm=q['Dmax_[mm]'],source='MDF row '+str(idx)))
    ans=pd.concat([y,pd.DataFrame(mg)])
    assert set(ans.id)==set(c.id) and ans.relation.isin(['lt','eq']).all()
    t=c.merge(ans,on='id',validate='1:1').merge(read('data/tabulated_indices.csv'),how='left',on='id',validate='1:1')
    assert t.PHSS.notna().sum()==44 and t.mm.gt(0).all()
    t['series_max']=t.groupby('system').mm.transform('max')
    t['best']=t.mm.eq(t.series_max)
    assert t.loc[t.best,'relation'].eq('eq').all()
    t['role']=np.where(t.system=='Cu','location_only','location_and_selection')
    wada=dict(id='Wada01',system='Co',a=56,b=28,c=16,formula='Zr56Co28Al16',series='Wada2009',
              relation='eq',mm=18,series_max=18,best=True,source='table_2.3.2_303',role='alternative_location_only')
    rows=[]
    for p in t.to_dict('records')+[wada]:
        doi,casting,shape,criterion,note=SOURCES['Wada' if p['id']=='Wada01' else p['system']]
        note+=' '+{'Ni31':'Z58 исправлено на Zr58 в комплекте.','Ni30':'Ровно 5 мм.',
                   'Ni16':'Табличное Hmix −49,27 сохранено.','Co06':'7 мм только у Yu.',
                   'Mg799':'Взяты доли из MDF 65,56/25,43/9,01 без замены номиналами.',
                   'Mg816':'Mg 58,5 указан прямо в аннотации, сохранён.'}.get(p['id'],'')
        rows.append(dict(**p,order='/'.join(ELEMENTS[p['system']]),url='https://doi.org/'+doi,
                         casting=casting,shape=shape,criterion=criterion,notes=note.strip()))
    save('data_audit.csv',rows)
    return t
