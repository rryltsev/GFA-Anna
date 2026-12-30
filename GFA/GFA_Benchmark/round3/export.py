"""Additional diagnostics and decimal-comma exports of local results."""
from round3.cohort import *
from gfa_bench.metrics import evaluate_series,win
from gfa_bench.predict import tables
from gfa_bench.physics import score_compositions
from branch_H.method.hphase import import_phases,predict_with_rows
def tab(f):return pd.read_csv(R/(f+'.csv'))
def rus(df,path): df.to_csv(R/(path+'.csv'),index=False,encoding='utf-8-sig',sep=';',decimal=',',float_format='%.8g')
def run():
    d=read()
    u=tab('systems')
    novel=u[~u.original_RF]
    numeric=set(novel.system[novel.exact>0])
    assert len(novel)==16 and len(numeric)==15
    p=tab('predictions').set_index('obs_id')
    q=tab('series_metrics')
    # Exact-only rows, reapply the size and pair minima after filtering.
    ext=[]
    for s,g in d[d.system.isin(numeric)&(d.low==d.high)].groupby('system'):
        i,j=pairs(g)
        ok=len(g)>=5 and len(i)>=3
        rec=dict(system=s,n=len(g),pairs=len(i),eligible=ok)
        if ok:
            for k in ['W','negP','H']:rec[k]=win(p.loc[g.obs_id,k].values,i,j)/len(i)
        ext.append(rec)
    e=pd.DataFrame(ext);save(e,R/'exact_restricted.csv')
    print('strict exact',e[~e.eligible].to_string(index=False),e.eligible.sum(),e[e.eligible][['n','pairs']].sum(),e[['W','negP','H']].mean())
    print('at least 10',sum(u.n>=10), sum(novel.n>=10),sum(novel.n.ge(10)&novel.exact.gt(0)))
    # H15 alternates, separate from primary analyses.
    r,h=tables();s='B-Co-W';g=d[d.system==s];trials=[]
    rows=import_phases(R/'phases/phases.csv')
    for new in ['W3CoB6','W3CoB3',None]:
        rr=[w if w['formula']!='W3CoB6' else dict(w,formula=new) for w in rows if new or w['formula']!='W3CoB6']
        m=predict_with_rows(s,r,h,rr)
        S=score_compositions(g[['x1','x2','x3']].to_numpy(),m)
        out,_=evaluate_series(g,pd.DataFrame({k:S[k] for k in ('H','H15')},index=g.obs_id),m)
        trials.extend(dict(v,phase=new or 'omitted',centres=m['centres'][v['method']]) for v in out)
    save(trials,R/'h15/W3Co.csv');print(pd.DataFrame(trials)[['phase','method','C','hit2']])
    cross=[];ab=[]
    lut={}
    for group,kind,mfile in [('h15','сечения','allowlist'),('structural','структуры','structural_allowlist')]:
        a=tab(group+'/series');a=a[a['mode']=='core']
        meta=tab('phases/'+mfile).set_index('system')
        T=tab(group+'/predictions');T=T[T['mode']=='core'].set_index('obs_id')
        for s,ss in a.groupby('system'):
            z=ss.set_index('method')
            pp=d[d.system==s];i,j=pairs(pp)
            P0=T.loc[pp.obs_id]
            scoring=lambda v:np.where(v[j]-v[i]>1e-9,1.,np.where(abs(v[j]-v[i])<=1.e-9,.5,0.))
            shift=scoring(P0.H15.to_numpy())-scoring(P0.H.to_numpy())
            assert np.isclose(shift.mean(),z.loc['H15','C']-z.loc['H','C'])
            x=meta.loc[s]
            cross.append(dict(system=s,coverage=kind,novel=s in set(novel.system),binary=x.binary_core,ternary=x.ternary_core,extra=x.extra,
                n=len(pp),pairs=len(i),H=z.loc['H','C'],H15=z.loc['H15','C'],delta=shift.mean(),better=sum(shift>0),worse=sum(shift<0),
                unchanged=sum(shift==0),hit2_H=z.loc['H','hit2'],hit2_H15=z.loc['H15','hit2'],source=x.reference,comment=x.caution))
            for ix in np.flatnonzero(shift!=0):
                ab.append(dict(system=s,coverage=kind,lower=pp.formula.iloc[i[ix]],D_lower=pp.Dmm.iloc[i[ix]],upper=pp.formula.iloc[j[ix]],D_upper=pp.Dmm.iloc[j[ix]],delta=shift[ix]))
            assert s not in lut;lut[s]=kind
    v=pd.DataFrame(cross);save(v,R/'H15_all.csv');save(ab,R/'h15/pair_changes.csv')
    print(v[['system','better','worse','unchanged','hit2_H','hit2_H15']].to_string(index=False))
    v.columns=['Система','Основание','Новая тройка','Двойные','Тройные','Дополнительно','Составов','Пар','C H','C H15','Разность C','Пар лучше','Пар хуже','Без изменения','Попадание за 2 H','Попадание за 2 H15','Источник','Ограничения']
    rus(v,'H15_системы')
    raw=d[~d.previous_RF_system].copy()
    raw['flag']=raw.system.map(lut).fillna('нет допуска')
    raw['числовой ряд']=raw.system.isin(numeric)
    raw['точный Dmax']=raw.low.where(raw.low==raw.high)
    raw['Нижняя']=raw.low.where(raw.low>0)
    raw['Верхняя']=raw.high.where(np.isfinite(raw.high))
    raw['точка']=raw.Dmm.str.replace(',', '; ',regex=False).str.replace('.',',',regex=False)
    raw['url']=raw.doi.map(lambda t:'https://doi.org/'+t if t.lower().startswith('10.') else 'https://patents.google.com/patent/'+t.upper())
    raw=raw.join(p[['W','negP','H']],on='obs_id')
    hp=pd.concat([tab(group+'/predictions').query("mode=='core'").set_index('obs_id').H15 for group in ('h15','structural')])
    raw=raw.join(hp,on='obs_id').sort_values(['числовой ряд','system'],ascending=[False,True],kind='stable')
    y=raw[['system','formula','точка','точный Dmax','Нижняя','Верхняя','open_low','open_high','числовой ряд','method','page','location','url','screened','previous_RF_superset','flag','W','negP','H','H15','obs_id']].copy()
    y.columns=['Система','Состав, ат.%','Dmax, мм (значение или граница)','Точный Dmax, мм','Нижняя граница, мм','Верхняя граница, мм','Открыта слева','Открыта справа','Входит в 15','Метод','Страница','Позиция','Источник','Просмотр Landolt','Встречалась в составе многокомпонентных','Источник H15','W','−P','H','H15','ID']
    rus(y,'Dmax_16');rus(y[y['Входит в 15']],'Dmax_15')
    assert (len(y),y['Входит в 15'].sum())==(273,183)
    for k in ('Dmax_15','H15_системы','Dmax_16'):
        df=pd.read_csv(R/(k+'.csv'),sep=';',decimal=',');assert not df.duplicated().any()
    print('emitted')
if __name__=='__main__':run()
