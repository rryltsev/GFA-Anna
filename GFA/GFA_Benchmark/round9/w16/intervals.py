"""Exact finite distribution of the paired empirical bootstrap for fixed system metrics."""
from .results import *
from math import lcm
from functools import lru_cache
@lru_cache(None)
def samples(k):
    # Count multiplicities of sorted draws to recover the full ordered support.
    weights=[]
    for draw in combinations_with_replacement(range(k),k):
        ct=Counter(draw)
        ways=factorial(k)//prod(factorial(i)for i in ct.values())
        weights.append((draw,ways))
    assert len(weights)==comb(2*k-1,k)and sum(w for d,w in weights)==k**k
    return weights
def interval(effects,sizes):
    k=len(effects);vec=samples(k)
    scale=lcm(*(t.denominator for t in effects))
    ints=[int(t*scale)for t in effects]
    freq=Counter()
    for draw,w in vec:
        total=sum(ints[i]for i in draw)
        base=sum(sizes[i]for i in draw)
        freq[total,base]+=w
    values=sorted((F(u,scale*v),c)for (u,v),c in freq.items())
    assert sum(w for _,w in values)==k**k
    def q(num):
        cumul=0
        for v,w in values:
            cumul+=w
            if cumul*40>=k**k*num:return v
        raise RuntimeError()
    return [k,len(vec),k**k,sum(effects)/sum(sizes),q(1),q(39)]
def main(results,rec=False):
    scores,caseset,ref=results
    out=[];ctrl={(r['metric'],r['left'],r['right']):r for r in rows(B/'cluster.csv')}
    for case in ['all','no_patent']:
        for j,metric in [(1,'C'),(2,'hit2')]:
            for left,right in [('W','negP'),('H','negP'),('H','W'),('RF','negP')]:
                effects={s:scores[case,s,left][j]-scores[case,s,right][j] for s in caseset[case]}
                group=defaultdict(list)
                for s,t in effects.items():group[ref[s]].append(t)
                for mode,values,sizes in [('Системы',list(effects.values()),[1]*len(effects)),('Источники',list(map(mean,group.values())),[1]*len(group)),('Источники с весом систем',list(map(sum,group.values())),list(map(len,group.values())))]:
                    k,counts,ordered,base,low,high=interval(values,sizes)
                    if mode=='Источники с весом систем':
                        assert base==mean(effects.values())
                        if case=='all' and (metric,left,right)in ctrl:
                            c=ctrl[metric,left,right]
                            for a,b in zip([base,low,high],[c['observed'],c['q025'],c['q975']]):assert abs(a-num(b))<F('1e-12')
                    out.append([cases[case],mode,names[left],names[right],'C' if j==1 else'Hit@2',k,counts,ordered,fmt(base,9),fmt(low,9),fmt(high,9),str(base),str(low),str(high)])
    save('Интервалы.csv',['Выборка','Единица повторного отбора','Метод A','Метод B','Метрика','Групп','Векторов кратностей','Упорядоченных выборок','A минус B','Квантиль 2,5%','Квантиль 97,5%','Разность точно','Низ точно','Верх точно'],out,rec)
    print('Exact weighted percentiles',len(out),'cases. W minus negP')
    for r in out:
        if r[2:5]==['W','−P','C']:print(*r[:2],*r[8:11])
if __name__=='__main__':main(validation(check_data(False),False),'--record'in sys.argv)
