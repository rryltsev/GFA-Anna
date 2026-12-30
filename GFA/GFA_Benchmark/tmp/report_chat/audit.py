"""Запуск из GFA_Benchmark. Локальная сверка для отчёта, только чтение архивов."""
import csv,itertools,hashlib,json,runpy
from pathlib import Path as P
from collections import defaultdict, Counter
from statistics import mean
from fractions import Fraction
w=P('round9')
def rows(p, sep=','):
    with P(p).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp,delimiter=sep))
def v(z): return float(z.replace(',','.'))
def idx(p):return {i['obs_id']:i for i in rows(p)}
def system(s):return s.replace('-','–')
def sha():
    h=json.loads((w/'w16/manifest.json').read_bytes())['sha256']
    ok=sum(hashlib.sha256(P(k).read_bytes()).hexdigest()==z for k,z in h.items())
    assert ok==len(h)==176
    return ok
score=runpy.run_path('round9/w16/phases/check.py',run_name='aux')['ranks']
syslist={r['Система']:r for r in rows(w/'Системы.csv',';')}
dots=rows(w/'Dmax.csv',';')
pred=idx('round8/predictions.csv')
assert len(pred)==len(dots)==120 and set(pred)=={i['obs_id'] for i in dots}
for i in dots:
    r=pred[i['obs_id']]
    assert i['Состав, ат.%']==r['formula'] and v(i['Dmax, мм'])==v(r['low']) and i['Система']==r['system']
    assert len([j for j in (1,2,3) if Fraction(i[f'x{j} (точно)'])>0])==3
    assert sum(Fraction(i[f'x{j} (точно)']) for j in (1,2,3))==1
used=Counter()
g=defaultdict(lambda:defaultdict(list))
for b in ('h15','partial','structural'):
    for i in rows(f'round7/{b}/predictions.csv'):
        k=i['obs_id']
        if i['mode']!='core' or k not in pred:continue
        r=pred[k]
        assert r['formula']==i['formula'] and v(i['Dmm'])==v(r['low']) and r['system']==i['system']
        for a,c in [('W','W'),('H','H'),(b+'_core','H15')]:assert abs(v(r[a])-v(i[c]))<1.e-9
        if 'HE' in r:assert abs(v(i['HE'])-v(r['HE']))<1.e-9
        r['HE']=i['HE']
        used[k]+=1
        g[b][r['system']].append(i)
assert Counter(used.values())=={1:92,2:28}
methods=['W','negP','H','RF','HE']
for r in pred.values():g['all'][r['system']].append(dict(r,Dmm=r['low']))
metrics=defaultdict(dict)
cases=rows('round9/Сравнение.csv',';')
for branch,sy in g.items():
    for s,rs in sy.items():
        for m in (methods if branch=='all' else ['W','W10','H','H15','HE','HE15']):
            n,c,h,count=score([v(i['Dmm']) for i in rs],[v(i[m]) for i in rs])
            assert n==int(syslist[s]['Пар'])
            metrics[branch].setdefault(m,{})[s]=(float(c),float(h),n,count)
            if branch=='all' and m!='HE':
                for lab,a in [('C',c),('Hit@2',h)]:
                    assert abs(v(syslist[s][lab+'('+m.replace('negP','−P')+')'])-a)<5.1e-7
D=metrics['all']
def macro(m,idx=0,sel=None,b='all'):
    return mean(t[idx] for s,t in metrics[b][m].items() if sel is None or s in sel)
for r in cases:
    if r['Вариант']=='all':
        for k,lab in [(0,'C'),(1,'Hit@2')]:assert abs(macro(r['Метод'].replace('−P','negP'),k)-v(r[lab]))<1e-9
if __name__=='__main__':
    print('Verified',sha())
    for b,ms in metrics.items():
        print(b,[(m,round(macro(m,b=b),6),round(macro(m,1,b=b),6)) for m in ms])
    print('pair-weighted C',[(m,sum(z[0]*z[2] for z in D[m].values())/641) for m in methods])
    for s in syslist:
        a=[k for k in syslist if k!=s]
        print('drop',s,round(macro('W',0,a)-macro('negP',0,a),6),D['W'][s][3])
    for win in [1,3,4]:
        sel=[s for s,x in syslist.items() if len(x['Составы с максимальным Dmax'].split(', '))==win]
        print('leaders',win,sel,[(m,round(macro(m,1,sel),5)) for m in methods],mean(v(syslist[s]['Случайный Hit@2']) for s in sel))
    print(collections if False else 'OK')
