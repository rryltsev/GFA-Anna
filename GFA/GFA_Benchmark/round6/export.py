"""Human-readable, UTF-8 exports and full per-pair changes."""
from round6.score import *
from round6.phasefit import FILES,verify
def rus(a,f):
    a.to_csv(R/(f+'.csv'),sep=';',decimal=',',float_format='%.10g',index=False,encoding='utf-8-sig')
def url(k):
    return 'https://doi.org/'+k if k.startswith('10.') else 'https://patents.google.com/patent/'+k.upper()
def allchoices(d,p):
    rows=[]
    for k,x in variants6(d).items():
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
    nmap={'abstract+Fig.2':'3 мм, максимум по аннотации и рис. 2',
          'Fig.1+dc_in_JNCS':'2 мм условно. Значение с рис. 1 названо критическим в другой статье тех же авторов. Без неё ≥2 мм',
          'Fig.1_lower_bound':'Только диаметр на карте, предел не установлен'}
    ii=data.system==LA
    data.loc[ii,'note']=data.loc[ii,'basis'].map(nmap)
    data['reference2']=data.corroboration.dropna().map(url)
    data['single']=data.record
    data.loc[data.basis=='Fig.1+dc_in_JNCS','single']='>=2'
    data['tier_label']=np.where(data.low==data.high,'число','граница')
    data.loc[data.basis=='Fig.1+dc_in_JNCS','tier_label']='условное число'
    for fname,group in [('Dmax_15',data),('Al_C_La',data[ii])]:
        a=group[['system','formula','record','published','min_d','max_d','open_low','open_high','method','link','page','location','higher','W','negP','H','h15','structural','partial','RF','note','tier_label','Fig1_mm','single','reference2','obs_id']].copy()
        a.columns=['Система','Состав, ат.%','Запись Dmax, мм','Численный Dmax, мм','Нижняя граница, мм','Верхняя граница, мм','Открыта слева','Открыта справа','Метод','Первоисточник','Страница','Локатор','В многокомпонентном обучении','W','−P','H','H15 сечения','H15 структуры','H15 частичные','RF','Примечание','Тип записи','На карте La–Al–C, мм','По одному источнику, мм','Проверка dc','ID']
        if fname=='Al_C_La':assert len(a)==24
        rus(a,fname)
    u=tab('coverage');original=pd.read_csv('round4/coverage.csv')
    r5=pd.read_csv('round5/coverage.csv')
    for s in ['Cu-Ga-La','Al-Fe-Nd']:
        original=pd.concat([original,r5[r5.system==s]],ignore_index=True)
    filtered=[]
    for s in sorted(set(original.system)|set(u.system)):
        row=original[original.system==s];used=u[u.system==s]
        if len(used):
            v=used.iloc[0];why={'kept':'сохранена','new':'условно, требуется подтверждение 2 мм по второй статье','alternative':'резерв, неоднозначность аморфности'}[v.tier]
        elif s in ['Cu-Ga-La','Al-Fe-Nd']:
            v=row.iloc[0];why='исключена по заданию' if s=='Cu-Ga-La' else 'прежний резерв, неоднозначность аморфности'
        else:
            v=row.iloc[0];why=', '.join(k for k,cond in [('исключена по заданию',s=='B-Co-Ta'),('Landolt',v.screened),('прежняя RF',v.original_RF),('только границы',not v.exact),('прежняя дополнительная проверка',s=='B-Fe-Y')] if cond)
        assert why
        filtered.append([s,flags[s in set(u[u.target_group].system)],why,int(v.n),int(v.exact),int(v.pairs),url(v.origin)])
    rus(pd.DataFrame(filtered,columns=['Система','Включена','Решение','Составов','Численных','Пар','Источник']),'Отбор')
    print(g.iloc[:6,:14].round(4).to_string(index=False))
if __name__=='__main__':run()

