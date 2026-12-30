"""Export the current cohort and separate H15 tiers. Retain repeats across tiers explicitly."""
from round4.cohort import *
from round4.phasefit import FILES,L,verify
from gfa_bench.metrics import win
def tab(k):return pd.read_csv(R/(k+'.csv'),float_precision='round_trip')
def rus(a,f):
    a.to_csv(R/(f+'.csv'),sep=';',decimal=',',float_format='%.10g',index=False,encoding='utf-8-sig')
def run():
    d=read();verify()
    U=tab('systems').set_index('system')
    y=U[U.target_group]
    assert len(y)==15 and y.origin.nunique()==13
    flags={k:('да' if bool(k) else 'нет') for k in [False,True]}
    s=tab('predictions').set_index('obs_id')
    prev=pd.read_csv('round3/predictions.csv',float_precision='round_trip').set_index('obs_id')
    for k in ['W','negP','H','A0']:
        assert np.allclose(s.loc[prev.index,k],prev[k],rtol=0,atol=1e-9,equal_nan=True)
    obs=d[d.system.isin(y.index)].copy().sort_values('system',kind='stable').reset_index(drop=True)
    assert len(obs)==185 and obs.duplicate_group.is_unique and not obs.screened.any() and not obs.previous_RF_system.any()
    assert not obs.previous_RF_point.any() and not obs.previous_RF_source.any()
    short=obs[obs.low==obs.high]
    rows=[]
    for system,g in short.groupby('system'):
        i,j=pairs(g);q=len(i);ok=len(g)>=5 and q>=3
        row=dict(system=system,n=len(g),pairs=q,admit=ok)
        if ok:
            for k in ('W','negP','H','A0'):
                row[k]=win(s.loc[g.obs_id,k].values,i,j)/q
        rows.append(row)
    save(rows,R/'exact_only.csv');e=pd.DataFrame(rows);print(e[e.admit][['n','pairs']].sum(),e[['W','negP','H']].mean())
    raw=obs.join(s[['W','negP','H']],on='obs_id')
    raw['value']=raw.low.where(raw.low==raw.high)
    raw['url']=raw.doi.map(lambda k:'https://doi.org/'+k if k.startswith('10.') else 'https://patents.google.com/patent/'+k.upper())
    raw['Dmm']=raw.Dmm.str.replace(',', '; ',regex=False).str.replace('.',',',regex=False)
    raw['max_d']=raw.high.where(np.isfinite(raw.high))
    raw['min_d']=raw.low.where(raw.low>0)
    raw['higher']=raw.previous_RF_superset.map(flags)
    raw['note']=raw.system.map({'B-Co-Ta':'Первичная таблица, индивидуальные XRD в этой работе не проверены',
      'Mg-Yb-Zn':'Патент, подтверждение геометрии и фазового состояния выборочное',
      'Al-Co-Ho':'Только инжекция, 10 мм при литье наклоном отдельно','B-Co-Er':'Для неудач координаты считаны с рисунка'})
    cross=[];changed=[];status={system:[] for system in U.index}
    labels={'h15':'Сечения','structural':'Структуры','partial':'Частичные данные'}
    for k,(phases,allow) in FILES.items():
        a=tab(k+'/series');a=a[a['mode']=='core']
        meta=pd.read_csv(L/allow).set_index('system')
        ts=tab(k+'/predictions');ts=ts[ts['mode']=='core'].set_index('obs_id')
        raw=raw.join(ts.H15.rename(k),on='obs_id')
        b=tab(k+'/balances')
        for system,g in a.groupby('system'):
            status[system].append(labels[k])
            z=g.set_index('method');d1=d[d.system==system];i,j=pairs(d1)
            p=ts.loc[d1.obs_id]
            def score(v):
                v=v.to_numpy()
                return np.where(v[j]-v[i]>1e-9,1.,np.where(abs(v[j]-v[i])<=1.e-9,.5,0.))
            sh=score(p.H15)-score(p.H)
            assert abs(sh.mean()-(z.loc['H15','C']-z.loc['H','C']))<1e-8
            m=meta.loc[system]
            q=b[(b['mode']=='core')&(b.method=='H15')&(b.system==system)]
            cross.append(dict(system=system,group=k,primary=system in y.index,binary=m.binary_core,ternary=m.ternary_core,extra=m.extra,n=len(d1),
                 pairs=len(i),H=z.loc['H','C'],H15=z.loc['H15','C'],delta_pp=100*sh.mean(),better=(sh>0).sum(),worse=(sh<0).sum(),
                 hit_H=z.loc['H','hit2'],hit_H15=z.loc['H15','hit2'],shift_max=q.shift_TV.max(),source=m.reference,note=m.caution))
            for l in np.flatnonzero(sh!=0):
                changed.append(dict(system=system,group=k,lower=d1.formula.iloc[i[l]],upper=d1.formula.iloc[j[l]],D_lower=d1.Dmm.iloc[i[l]],D_upper=d1.Dmm.iloc[j[l]],delta=sh[l]))
    x=pd.DataFrame(cross)
    assert len(x)==26 and x.system.nunique()==24 and x[x.primary].system.nunique()==14
    save(x,R/'phase_comparison.csv');save(changed,R/'phase_pair_changes.csv')
    x.group=x.group.map(labels);x.primary=x.primary.map(flags)
    x.columns=['Система','Основание','Входит в 15','Двойные','Тройные','Доп. точки','Составов','Пар','C H','C H15','ΔC, п. п.','Пар лучше','Пар хуже','За 2 H','За 2 H15','Макс. сдвиг, ат.%','Источник фаз','Ограничения']
    rus(x,'H15_системы')
    u=U.reset_index();u['availability']=u.system.map(lambda j:', '.join(status[j]) or 'нет подтверждённого перечня')
    u['reason']=u.apply(lambda r:', '.join([v for v,t in [('прежняя RF',r.original_RF),('просмотр Landolt',r.screened),('только границы',not r.exact)] if t]) or 'входит',axis=1)
    u=u[['system','n','exact','pairs','reason','original_RF','screened','old_superset','secondary_before','availability','W','negP','H','RF','origin']]
    for k in ('original_RF','screened','old_superset','secondary_before'):u[k]=u[k].map(flags)
    u.columns=['Система','Составов','Численных Dmax','Пар','Отбор','Прежняя RF','Просмотр Landolt','В многокомпонентном обучении','Ранее как дополнительный ряд','Фазы H15','C W','C −P','C H','C RF','Первоисточник']
    rus(u,'Отбор_26')
    raw=raw[['system','formula','Dmm','value','min_d','max_d','open_low','open_high','method','url','page','location','higher','W','negP','H','h15','structural','partial','note','obs_id']]
    raw.columns=['Система','Состав, ат.%','Запись Dmax, мм','Численный Dmax, мм','Нижняя граница, мм','Верхняя граница, мм','Открыта слева','Открыта справа','Метод','Первоисточник','Страница','Таблица или рисунок','Встречалась в многокомпонентном обучении','W','−P','H','H15 сечения','H15 структуры','H15 частичные данные','Примечание','ID']
    rus(raw,'Dmax_15_Landolt')
    zz=pd.read_csv(R/'Dmax_15_Landolt.csv',sep=';',decimal=',')
    assert list(obs.obs_id)==list(zz.ID) and zz['Численный Dmax, мм'].count()==161
    assert np.allclose(zz['Нижняя граница, мм'].fillna(0),obs.low) and np.allclose(zz['Верхняя граница, мм'].fillna(np.inf),obs.high)
    assert set(y.index)-set(x['Система'])=={'Cu-P-Pt'}
    print('verified',len(obs),'observations and',len(x),'inventory-system pairs')
if __name__=='__main__':run()
