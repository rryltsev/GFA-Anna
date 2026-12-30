"""First wave of R9. Reproduce physical eligibility and retain censored observations separately."""
import csv,hashlib,json,datetime,re
from pathlib import Path
from round8.strict import data,parse,historic,lock
from round9.range_ho import check_range
import numpy as np,pandas as pd
R=Path('round9');A=Path('round8');L=Path('literature_request')
def rows():
    obs=[]
    for name in ['light','transition']:
        with (R/name/'reserve.csv').open(encoding='utf-8-sig',newline='') as f:
            for raw in csv.DictReader(f):
                r={k:raw[k] for k in ('system','formula','kind','Dmm','url','locator','note')}
                r['protocol']=raw.get('protocol') or 'CN120210694A_Cu_XRD'
                r['origin']=raw.get('earlier_proxy') or ''
                r['related']=raw.get('related_doi') or ''
                r['id']=name+':'+str(len(obs)+1)
                obs.append(r)
    return pd.DataFrame(obs)
def study():
    lock();check_range()
    strict,prev=data()
    blocked=set((A/'mining/excluded.txt').read_text().splitlines())
    chem,doi,comp,sup=historic()
    a=rows()
    assert a.kind.value_counts().to_dict()=={'exact':7,'bound':7,'sample':3}
    assert len(a)==17 and a.system.nunique()==6
    assert set(a.system).isdisjoint(set(strict.system)|blocked)
    assert not a.duplicated(['protocol','formula']).any()
    for b in a.itertuples():
        p=parse(b.formula)
        assert len(p)==3 and '-'.join(sorted(p))==b.system and abs(sum(p.values())-100)<1.e-6
        assert min(p.values())>0 and not any(set(p)<=t for t in sup)
        assert b.url.startswith('https://') and b.locator and b.note
        assert b.url.removeprefix('https://doi.org/').lower() not in doi
        assert b.related.lower() not in doi
    a['d']=pd.to_numeric(a.Dmm.where(a.kind=='exact'))
    a['lim']=a.Dmm.where(a.kind=='bound','').str.replace('>=','≥',regex=False).str.replace('.',',',regex=False)
    a.loc[a.formula=='Nd61Fe30Zn9','lim']='2,5 ≤ Dmax < 4'
    a['sample']=pd.to_numeric(a.Dmm.where(a.kind=='sample'))
    assert a.loc[a.kind=='exact','d'].gt(0).all()
    assert ((a.lim!='').astype(int)+a.d.notna().astype(int)+a['sample'].notna().astype(int)).eq(1).all()
    summary=[]
    for (system,protocol),v in a.groupby(['system','protocol']):
        q=v.dropna(subset=['d'])
        vals=q.d.to_numpy()
        npair=(vals[:,None]<vals).sum()
        summary.append([system,protocol,len(v),len(q),v.lim.ne('').sum(),v['sample'].notna().sum(),npair,
                        'да' if len(q)>=5 and npair>=3 else 'нет'])
    t=pd.DataFrame(summary,columns=['Система','Серия','Составов','Чисел','Границ','Только размер','Строгих пар по числам','Допуск'])
    assert (t['Допуск']=='нет').all()
    b=a[['system','formula','d','lim','sample','protocol','url','locator','note','origin','related']].copy()
    b.columns=['Система','Состав, ат.%','Численный Dmax, мм','Граница, мм','Только размер образца, мм','Серия','Ссылка','Локатор','Комментарий','Ранее во вторичных таблицах','Связанная публикация']
    for o,n in [(b,'Резерв_01'),(t,'Отбор_01')]:
        o.to_csv(R/(n+'.csv'),index=False,encoding='utf-8-sig',sep=';',decimal=',',float_format='%.10g')
    print(t.to_string(index=False))
    cs=pd.read_csv(R/'catalog/leads.csv')
    x=cs[~cs.possible_proxy].drop_duplicates(['system','formula'])
    assert set(x.groupby('system').size().loc[lambda v:v>=5].index)<=set(strict.system)
    errors=pd.read_csv(R/'catalog/errors.csv')
    for s in errors.raw.dropna():
        e=set(re.findall(r'[A-Z][a-z]?',str(s)))
        assert len(e)!=3 or '-'.join(sorted(e)) in blocked
    print('Screen',len(x),x.system.nunique(),'excluded labels',len(errors),'no formula',errors.raw.isna().sum())
    check=pd.read_csv(R/'phase/validation.csv')
    c=pd.read_csv(R/'ho/summary.csv')
    assert len(c)==16
    for k in ['C','Hit2','correct','better','worse']:np.testing.assert_allclose(check[k],c[k],atol=1e-8)
    y=pd.read_csv(R/'ho/range.csv')
    assert len(y)==80 and y.max_error.max()<1e-8 and y.Hit2.max()==0
    q=pd.read_csv(L/'Очередь_09.csv',sep=';',dtype=str)
    assert q.DOI.str.lower().is_unique and q['№'].is_unique
    for fname,v in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
        assert set((L/(fname+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(v.DOI)
    assert set((L/'Все_DOI_08.txt').read_text(encoding='utf-8-sig').splitlines())<=set(q.DOI)
    print('OK. Accepted earlier',len(strict),'New 0','Phase masks',len(check),'scans',len(y),'DOI',len(q))
if __name__=='__main__':study()
