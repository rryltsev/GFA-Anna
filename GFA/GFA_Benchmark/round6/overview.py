"""One row per chemistry. Preserve missing phase entries, without mixing the branches."""
from round6.export import rus,url,read,tab,pd,np,LA,R
def run():
    d=read()
    u=tab('coverage')
    a=tab('phase_effects').query("mode=='core'")
    f=tab('series_metrics').query("subset=='target'").pivot(index='system',columns='method',values='C')
    summary=[]
    for v in u.itertuples():
        g=a[a.system==v.system].set_index('folder');m=f.loc[v.system]
        assert g.index.is_unique
        r=[v.system,'условно, с подтверждением по JNCS' if v.system==LA else 'да',v.n,v.exact,v.n-v.exact,v.pairs,
           'да' if v.old_superset else 'нет',url(v.origin),m.W,m.negP,m.H,m.RF]
        for j in ['h15','partial','structural']:r.append(g.loc[j].H15 if j in g.index else np.nan)
        r.extend([' / '.join([{'h15':'полное сечение','partial':'частичное сечение','structural':'структуры'}[x] for x in g.index]) if len(g) else 'нет допуска',
                  ' | '.join(g.ref) if len(g) else ''])
        summary.append(r)
    rus(pd.DataFrame(summary,columns=['Система','Включение','Составов','Численных','Границ','Сравнимых пар','Входит в многокомпонентный сплав прежней RF','Основная работа','C W','C −P','C H','C RF','C H15 полное','C H15 частичное','C H15 структуры','Охват H15','Материалы по фазам']),'Системы_15')
    old=pd.read_csv(R/'Dmax_15.csv',encoding='utf-8-sig',sep=';',dtype=str,keep_default_na=False)
    strict=old[old['Система']!=LA].drop(columns=['RF','На карте La–Al–C, мм','По одному источнику, мм','Проверка dc'])
    assert len(strict)==179 and strict['Система'].nunique()==14
    rus(strict,'Dmax_14')
    q=tab('bounds_verified')
    b=q[['system','formula','threshold','XRD','location','doi']].copy()
    b.doi=b.doi.map(url)
    b.XRD=b.XRD.map({'halo':'аморфное гало','weak peaks':'слабые пики','crystalline peaks':'кристаллические пики'})
    b.columns=['Система','Состав, ат.%','Граница, мм','Рентгенограмма','Рисунок','Источник']
    rus(b,'Пороговые_ряды')
    print('Summary exported for',len(summary),'systems')
if __name__=='__main__':run()
