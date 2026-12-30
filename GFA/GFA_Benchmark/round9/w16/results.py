"""Final independent checks and versioned tables. Local Python from GFA_Benchmark."""
from pathlib import Path as P
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from collections import defaultdict, Counter
from math import comb, factorial, prod
from statistics import mean
import csv,sys,hashlib,json,io,re
W=P('round9');T=W/'w16';D=W/'w15';V=W/'w14';B=W/'w13';M=W/'w12';R=P('round8')
L=P('literature_request')
strict=['W','negP','H','RF'];names={'negP':'−P','RF':'RF','H':'H','W':'W','h15_core':'H15','partial_core':'Частичные данные','structural_core':'Структурные данные'}
cases={'all':'Основная','no_patent':'Без патента','ten':'Без трёх отметок 10 мм Ce','combined_no_patent':'Все исключения без патента'}
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def js(p):return json.loads(P(p).read_bytes())
def read(p):return P(p).read_text(encoding='utf-8-sig')
def rows(p,sep=','):
    with P(p).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def rc(p):return rows(p,';')
def num(x):return F(str(x).replace(',','.'))
def fmt(x,d=6):return f'{float(x):.{d}f}'.replace('.',',')
def save(p,header,data,record):
    path=W/p
    buf=io.StringIO(newline='');w=csv.writer(buf,delimiter=';',lineterminator='\r\n')
    w.writerow(header)
    for r in data:
        v=list(r);assert len(v)==len(header),p;w.writerow(v)
    b=buf.getvalue().encode('utf-8-sig')
    if record and not path.exists():path.write_bytes(b)
    assert path.read_bytes()==b,p
def chemistry(a):
    p=re.findall(r'([A-Z][a-z]?)([0-9.]+)',a)
    assert ''.join(x+y for x,y in p)==a and len(set(x for x,_ in p))==len(p)==3
    vals={k:num(v)for k,v in p};assert min(vals.values())>0
    return tuple((k,vals[k]/sum(vals.values()))for k in sorted(vals))
def check_data(rec):
    core=rc(V/'Сверка_120.csv')
    x={r['obs_id']:r for r in rows(R/'observations.csv')};keys=set();sy=set();pub=set()
    assert len(x)==len(core)==120
    excluded=set(read(R/'mining/excluded.txt').splitlines())
    assert len(excluded)==762 and {'Cu-Ga-La','B-Co-Ta'}<=excluded and len(js('registration.json')['landolt_previously_screened'])==107
    assert set(js('registration.json')['landolt_previously_screened'])<=excluded
    for v in core:
        orig=x.pop(v['obs_id']);s=v['Система'];k=chemistry(v['Состав, ат.%']);f=V/v['Файл']
        assert s=='-'.join(n for n,_ in k)==orig['system']and s not in excluded
        assert orig['originating_doi']==v['Источник'] and v['Серия']==orig['series_id'] and orig['geometry']=='rod'
        assert orig['formula']==v['Состав, ат.%'] and num(orig['low'])==num(orig['high'])==num(v['Dmax, мм'])>0
        assert k not in keys and f.is_file()and v['Локатор']and v['Ссылка'].startswith('https://')
        assert all(num(v[f'x{i} (точно)'])==v0 for i,(_,v0)in enumerate(k,1))
        assert (s=='B-Co-W')==(v['Полное H15']=='1')
        keys.add(k);sy.add(s);pub.add(v['Источник'])
        v['Файл']='w14/'+v['Файл'];v['Полное H15']='да' if s=='B-Co-W'else'нет'
    assert not x and len(sy)==9 and len(pub)==7
    save('Dmax.csv',list(core[0]),[r.values()for r in core],rec)
    previous=rc(R/'Резерв.csv');night=rc(D/'Ночной_резерв.csv')
    day_keys={chemistry(x['Состав, ат.%'])for x in previous}
    assert len(day_keys)==len(previous)==29 and not keys&day_keys
    used=set();groups=defaultdict(list);rdata=[];log=[]
    for stage in range(1,16):
        raw=rc(W/('' if stage==1 else f'w{stage:02}')/f'Резерв_{stage:02}.csv')
        idx=[v for v in night if int(v['Этап'])==stage]
        assert len(raw)==len(idx)
        for j,(a,b)in enumerate(zip(raw,idx),2):
            assert list(a.values())==list(b.values())[3:]and int(b['Строка CSV'])==j
            s,c,n,bnd,size,g,link,loc,*_=a.values()
            k=chemistry(c);assert k not in keys|used|day_keys and s=='-'.join(z for z,_ in k)and s not in sy|excluded|{'Ag-P-Pt'}
            assert sum(map(bool,[n,bnd,size]))==1 and (not n or num(n)>0)and g and loc and link
            used.add(k);groups[s,g].append((c,n,bnd,size))
            rdata.append([s,c,n.replace('.',','),bnd,size.replace('.',','),b['Приблизительный Dmax'],g,link,loc,*_,stage,j])
        part=[x[2:5]for x in rdata if x[-2]==stage]
        log.append([stage,len(part),*(sum(bool(row[i])for row in part) for i in range(3)),('Этап_01.md'if stage==1 else f'w{stage:02}/README.md')])
    assert [sum(r[i]for r in log)for i in range(1,5)]==[86,13,37,36]
    assert len(used)==86 and len(groups)==57 and len({s for s,g in groups})==43
    h=list(rc(W/'Резерв_01.csv')[0])
    save('Резерв.csv',[*h[:5],'Приблизительный Dmax',*h[5:],'Этап','Строка этапа'],rdata,rec)
    save('w16/Прирост.csv',['Этап','В резерв','Числа','Границы','Размеры','Отчёт'],log,rec)
    decision=[]
    for (s,g),u in sorted(groups.items()):
        z=[num(k[1]) for k in u if k[1]]
        assert len(z)<=1
        decision.append([s,g,len(u),len(z),sum(bool(x[2])for x in u),sum(bool(x[3])for x in u),sum(i!=j for i,j in combinations(z,2)),5-len(z),'нет'])
    save('Отбор.csv',['Система','Серия','Составов','Чисел','Границ','Только размер','Неравных пар','Недостаёт чисел до пяти','Допуск'],decision,rec)
    return {r['obs_id']:r for r in core}
def score(y,p):
    # Unordered pairs. A tied prediction has half credit. Top two use all equiprobable boundary choices.
    assert len(p)==len(y)>=5
    ij=[(i,j)for i,j in combinations(range(len(y)),2)if y[i]!=y[j]]
    assert len(ij)>=3
    eps=F(1,10**9)
    tied=sum(abs(p[i]-p[j])<=eps for i,j in ij)
    right=sum(abs(p[i]-p[j])>eps and (p[i]-p[j])*(y[i]-y[j])>0 for i,j in ij)
    c=F(2*right+tied,2*len(ij))
    cut=sorted(p,reverse=True)[1]
    top={i for i,t in enumerate(p)if t>cut+eps}
    rest=[i for i,t in enumerate(p)if abs(t-cut)<=eps]
    best={i for i,t in enumerate(y)if t==max(y)}
    choose=list(combinations(rest,2-len(top)))
    hit=F(sum(bool((set(r)|top)&best)for r in choose),len(choose))
    chance=1-F(comb(len(y)-len(best),2),comb(len(y),2))
    return len(ij),c,hit,chance,right,tied,len(ij)-right-tied
def validation(core,rec):
    orig={r['obs_id']:r for r in rows(B/'predictions.csv')}
    rf=defaultdict(dict)
    for r in rows(V/'stress_raw.csv'):
        d=rf[r['case'],r['obs_id']];assert r['seed']not in d;d[r['seed']]=num(r['pred'])
    assert len(rf)==1412 and all(len(u)==3 for u in rf.values())
    by=defaultdict(lambda:defaultdict(list))
    for t in rows(V/'stress_members.csv'):
        if t['status']=='kept':by[t['case']][t['system']].append(t['obs_id'])
    sources={v['Система']:v['Источник']for v in core.values()}
    folds=rows(V/'stress_folds.csv')
    assert len(folds)==330
    for r in folds:
        case,s,seed=r['case'],r['test_system'],r['seed']
        assert r['source']==sources[s]
        tr={i for t,ids in by[case].items()if sources[t]!=sources[s] for i in ids}
        test=set(by[case][s])
        assert len(tr)==int(r['n_train'])and len(test)==int(r['n_test'])and not test&tr
        assert all(seed in rf[case,i]for i in test)
    control={(z['case'],z['system'],z['method']):z for z in rows(V/'stress_by_system.csv')}
    scores={};summary=[];sysout=[];checks=[];syrows=[]
    for case,gr in by.items():
        for s,ids in sorted(gr.items()):
            assert len({core[i]['Серия']for i in ids})==1
            y=[num(core[i]['Dmax, мм'])for i in ids]
            if case=='all':
                assert all(num(orig[i]['low'])==num(core[i]['Dmax, мм']) and s==orig[i]['system'] for i in ids)
                assert {i for i in core if core[i]['Система']==s}==set(ids)
            for m in strict+(['h15_core']if s=='B-Co-W'else[]):
                p=[mean(rf[case,i].values())if m=='RF'else num(orig[i][m])for i in ids]
                pair,c,h,a,right,tied,wrong=score(y,p)
                z=control[case,s,m]
                assert (int(z['n']),int(z['pairs']))==(len(ids),pair)
                assert all(abs(num(z[k])-v)<F('1e-12')for k,v in zip(['C','hit2','random'],(c,h,a))),(case,s,m)
                scores[case,s,m]=(pair,c,h,a)
                checks.append([case,s,m,len(ids),pair,right,tied,wrong,str(c),str(h),str(a)])
            if case=='all':
                meth=strict+['h15_core']
                best=[core[i]['Состав, ат.%']for i,v in zip(ids,y) if v==max(y)]
                syrows.append([s,len(ids),pair,len(set(y)),fmt(min(y),1),fmt(max(y),1),sources[s],core[ids[0]]['Ссылка'],'да'if s=='B-Co-W'else'нет',*(fmt(scores[case,s,m][i])if (case,s,m)in scores else'' for i in (1,2)for m in meth),fmt(a),', '.join(best)])
        for m in strict:
            stats=[scores[case,s,m]for s in gr]
            summary.append([case,names[m],len(gr),len({sources[s]for s in gr}),sum(map(len,gr.values())),sum(z[0]for z in stats),*(fmt(mean(z[i]for z in stats),9)for i in (1,2,3))])
    assert len(by)==13 and len(scores)==453
    for r in rows(V/'rational.csv'):
        if r['method']not in strict+['h15_core']:continue
        p,c,h,a=scores['all',r['system'],r['method']]
        assert [p,c,h,a]==[int(r['pairs']),num(r['C']),num(r['Hit2']),num(r['chance'])]
    assert [(sum(map(len,by[k].values())),sum(scores[k,s,'H'][0]for s in by[k]))for k in cases]==[(120,641),(104,602),(117,626),(82,384)]
    save('Системы.csv',['Система','Составов','Пар','Разных Dmax','Мин., мм','Макс., мм','Первоисточник','Ссылка','Допуск H15',*(v+'('+names[m]+')'for v in ['C','Hit@2']for m in strict+['h15_core']),'Случайный Hit@2','Составы с максимальным Dmax'],syrows,rec)
    save('Сравнение.csv',['Вариант','Метод','Систем','Источников','Составов','Пар','C','Hit@2','Случайный Hit@2'],summary,rec)
    save('w16/Контроль_метрик.csv',['Вариант','Система','Метод','Составов','Пар','Верно','Ничьи','Ошибки','C','Hit@2','Случайный Hit@2'],checks,rec)
    print('Verified',len(scores),'method/system blocks in',len(by),'scenarios with',len(folds),'forest fits')
    return scores,by,sources
def main(rec=False):
    core=check_data(rec);return validation(core,rec)
if __name__=='__main__':main('--record'in sys.argv)
