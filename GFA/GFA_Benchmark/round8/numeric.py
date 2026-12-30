"""Keep all numerical observations under the original history rule, with separate screening flags."""
from round8.strict import *
def full():
    lock()
    u,a=data()
    v=read()
    groups=a.loc[a['Численных Dmax']>=5].set_index('Система')
    v=v.loc[v.system.isin(groups.index)&v.low.eq(v.high)&(v.low>0)&np.isfinite(v.low)]
    assert v.duplicate_group.is_unique and (v.geometry=='rod').all()
    src=pd.read_csv(prev/'Dmax_15.csv',sep=';',decimal=',',dtype={'ID':str}).set_index('ID').loc[v.obs_id]
    src=src.drop(columns=['RF log10(мм)'])
    src['Разных Dmax']=v.system.map(groups['Различных диаметров']).values
    src['Строгих пар']=v.system.map(groups['Строгих пар по числам']).values
    src['Для сравнения по прежней новизне']=np.where(src['Строгих пар']>=3,'да','нет')
    src['В строгой выборке']=np.where(src.index.isin(u.obs_id),'да','нет')
    src['Причина исключения']=v.system.map(groups['Причины исключения']).values
    assert len(src)==157 and len(src[src['Строгих пар']>=3])==152
    src.index.name='obs_id'
    return src.sort_values(['Система','Численный Dmax, мм'],ascending=[True,False]).reset_index()
if __name__=='__main__':rus(full(),'Численные_14')
