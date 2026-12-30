"""Deterministic stress tests for the two predictions; independent grid start in every run."""
from sector import *
from copy import deepcopy
from scipy.spatial.distance import cdist
def test(tag):
    q=get('sector_roots').query("mode==@tag").sort_values('rank')
    res=[]
    for s in systems:
        o=q[q.system==s].iloc[:2]
        for what,scale in [('heat',1),('heat',5),('radius_pct',1)]:
            for factors in product((-scale,0,scale),repeat=3):
                z=deepcopy(spec)
                if what=='radius_pct':
                    for e,t in zip(s.split('-'),factors):z['r_pm'][e]*=1.+t/100
                m=Problem(z,s)
                if what=='heat':
                    for (i,j),t in zip(pairs,factors):m.h[i,j]=m.h[j,i]=m.h[i,j]+t
                try:
                    v=pd.DataFrame(list(m.sectors(85)))
                except (AssertionError, ValueError):
                    v=pd.DataFrame(list(m.sectors(240)))
                v=v[v['mode']==tag].sort_values('P')
                v['mark']=v.mark.str.replace('−','-')
                diffs=cdist(pp(o),pp(v.iloc[:2]),'cityblock')*50
                hd=max(diffs.min(0).max(),diffs.min(1).max())
                res.append(dict(system=s,change=what,scale=scale,d1=factors[0],d2=factors[1],d3=factors[2],
                    first=v.mark.iloc[0],second=v.mark.iloc[1],at1=v['at'].iloc[0],at2=v['at'].iloc[1],
                    same_pair=int(set(v.mark[:2])==set(o.mark)),same_second=int(v.mark.iloc[1]==o.mark.iloc[1]),
                    Hausdorff=hd,gap23=v.P.iloc[2]-v.P.iloc[1]))
    f=pd.DataFrame(res);write(tag+'_stress',f)
    z=f.groupby(['change','scale','system']).agg(kept_pair=('same_pair','sum'),kept_second=('same_second','sum'),max_shift=('Hausdorff','max'),min_gap=('gap23','min')).reset_index()
    write(tag+'_stress_summary',z)
    print(z.to_string(index=False))
    print(z.groupby(['change','scale'])[['kept_pair','kept_second']].sum())
if __name__=='__main__':test('alpha');test('third')
