"""Change the representation of recommended points while preserving the original ranks."""
from check import *

def round_at(x,step):
    # Greatest remainders. Ties are settled by the order of elements in the name.
    z=x/step
    y=np.floor(z)
    n=int(round(100/step-y.sum()))
    y[np.argsort(y-z,kind='stable')[:n]]+=1
    assert abs(y.sum()*step-100)<1.e-6
    return y*step

sets=[]
coords=[]
for step in [0.1,0.5,1.,2.,2.5]:
    original=w['x'].copy()
    w['x']=original.apply(lambda x:round_at(x,step))
    for idx,record in w.iterrows():
        coords.append(dict(step=step,system=record.system,mode=record['mode'],mark=record.mark,
                           rank=record['rank'],before=record['at'],after='/'.join(f'{v:g}' for v in record.x)))
    a1=calc(b)
    sets.append(report(step,a1[a1.method.str.startswith(('alpha','third'))]))
    if step==1:
        a1.to_csv(p/'series_integer.csv',index=False)
    w['x']=original
pd.DataFrame(coords).to_csv(p/'rounded_points.csv',index=False)
f=pd.concat(sets).rename(columns={'subset':'step'})
print(f.round(3).to_string(index=False))
f.to_csv(p/'rounded.csv',index=False)
q=pd.read_csv(p/'series.csv')
cuts=[]
for name,g in q.groupby('method'):
    for value in [2,2.5,3,4,5,6,7.5,10]:
        cuts.append(dict(method=name,d_max=value,hits=int((g.distance<=value+1.e-7).sum()),series=len(g)))
pd.DataFrame(cuts).to_csv(p/'thresholds.csv',index=False)
