"""Rational concordance and exact top-pair enumeration. No fitting or reclassification."""
from .audit import *
from itertools import combinations
M=W/'w12'
def fmt(x):return format(float(x),'.5f').replace('.',',')
def ce(rec=False):
 import pymupdf
 from round9.w12.rescan import excel
 papers=rows(D/'rare/Ce_review.csv')
 with pymupdf.open(D/'rare/CeReviewCN2.pdf')as f:
    assert any('10.1016/j.intermet.2012.09.015' in k.get('uri','')for k in f[11].get_links())
    words=f[5].get_text('words')
    actual={v[4]:[z[4]for z in sorted(words)if z[0]>385 and abs(z[1]-v[1])<2]for v in words if v[4].startswith('Ce70Ga')}
 assert len(papers)==len(actual)==9
 source=[v for v in rows(M/'secondary.csv')if v['source']=='4691' and v['system']=='Ce-Cu-Ga']
 assert len(source)==5
 name,xls=next(excel(M/'supp/4691_mmc1.xlsx'));assert name=='Data set'
 assert xls[38][1]=='10.1063/1.4996269'
 a={v['raw']:int(v['row'])for v in source}
 approved={v['formula']:v for v in rows(R/'observations.csv')if v['system']=='Ce-Cu-Ga'}
 data=[];changed=[]
 for v in papers:
    formula=v['formula'];d,g,tx=map(int,(v['Dmm'],v['Tg_K'],v['Tx_calculated_K']))
    assert actual[formula]==[str(d),str(g),str(tx-g)]
    if formula in approved:assert F(approved[formula]['Dmm'])==d
    else:assert formula=='Ce70Ga8.5Cu21.5'
    block=['']*8
    if formula in a:
        n=a[formula]
        _,_,c,g2,tx2,l2,d2=xls[n-1];assert c==formula
        block=[n,d2,g2,tx2,l2,int(d2)-d,int(g2)-g,int(tx2)-tx]
        assert all(block[-2:])
        if int(d2)!=d:changed.append(formula)
    data.append([formula,approved.get(formula,{}).get('obs_id',''),d,g,tx-g,tx,*block])
 assert changed==['Ce70Ga15Cu15']
 save('Сверка_Ce.csv',['Состав','obs_id','Обзор D, мм','Обзор Tg, K','Обзор ΔTx, K','Обзор Tg+ΔTx, K','4691 строка','4691 D, мм','4691 Tg, K','4691 Tx, K','4691 Tl, K','Разность D, мм','Разность Tg, K','Разность Tx, K'],data,rec,';')
 print('Ce review: 8/8 diameters. External 4691 overlap 5, differing D 1, differing Tg and Tx 5.')
def reserve(rec=False):
 old=rows(R/'Резерв.csv',';')
 previous={key(parse(r['Состав, ат.%'])) for r in old}
 assert len(previous)==len(old)==29
 masks=set((R/'mining/excluded.txt').read_text().splitlines())
 approved={u['system']for u in rows(R/'observations.csv')}
 accepted=set();o=[];z=collections.defaultdict(list)
 head=list(rows(W/'Резерв_01.csv',';')[0])
 save('Резерв_14.csv',head,[],rec,';')
 for i in range(1,15):
    p=W/(f'w{i:02}'if i>1 else '')/f'Резерв_{i:02}.csv'
    for j,v in enumerate(rows(p,';'),2):
        assert list(v)==head
        s,c,n,b,u,series,link,loc,*_=v.values()
        a=parse(c);k=key(a);assert s==triple(a) and series and link and loc
        assert sum(bool(t)for t in (n,b,u))==1 and (not n or F(n.replace(',','.'))>0)
        assert k not in previous|accepted and s not in masks|approved|{'Ag-P-Pt'}
        accepted.add(k);z[s,series].append((n,b,u))
        o.append([i,j,'да' if c=='Ta42Ni40Co18'else'нет',*v.values()])
 assert len(o)==82 and len(z)==53 and len({k[0]for k in z})==42
 save('Ночной_резерв.csv',['Этап','Строка CSV','Приблизительный Dmax',*head],o,rec,';')
 out=[];totals=[0,0,0]
 for (s,g),l in sorted(z.items()):
    c,b,u=[sum(bool(t)for t in r)for r in zip(*l)]
    totals=[x+y for x,y in zip(totals,(c,b,u))]
    pairs=sum(v!=w for v,w in combinations([F(t[0].replace(',','.'))for t in l if t[0]],2))
    assert c<=1 and not pairs
    out.append([s,g,len(l),c,b,u,pairs,'нет'])
 assert totals==[13,35,34]
 old=rows(B/'Отбор_01–13.csv',';')
 assert sorted([list(r.values())for r in old])==sorted([list(map(str,v))for v in out])
 save('Отбор_01–14.csv',list(old[0]),out,rec,';')
 print('R8 reserve separate',len(previous),'W1–14',len(o),'groups',len(z),'numbers/limits/specimens',*totals)
def metrics(y,z):
 zero=F('1e-9');n=len(y);full=range(n)
 idx=[(i,j)for i in full for j in full if y[i]<y[j]]
 less=equal=greater=0
 for i,j in idx:
    if z[j]>z[i]+zero:greater+=1
    elif z[i]>z[j]+zero:less+=1
    else:equal+=1
 k=len(idx);assert k==greater+equal+less
 cutoff=sorted(z)[-2]
 hi={i for i in full if z[i]>cutoff+zero}
 tie={i for i in full if abs(z[i]-cutoff)<=zero}
 def rate(samples):
    score=[int(max(y[i]for i in pair)==max(y))for pair in samples]
    return F(sum(score),len(score))
 top=rate([hi|set(q)for q in combinations(tie,2-len(hi))])
 baseline=rate(combinations(full,2))
 return [k,greater,equal,less,F(2*greater+equal,2*k),top,baseline]
def results(rec=False):
 observed={t['obs_id']:t for t in rows(D/'Сверка_120.csv',';')}
 pred=rows(B/'predictions.csv');series=rows(B/'series.csv')
 aggregate=rows(B/'macro.csv')
 types={r['method'] for r in aggregate}
 assert len(types)==13 and {r['obs_id']for r in pred}==set(observed)
 computed={};o=[];summary=[]
 for v in series:
    s,m=v['system'],v['method']
    sample=[t for t in pred if t['system']==s]
    y=[F(observed[t['obs_id']]['Dmax, мм'].replace(',','.')) for t in sample]
    assert all(F(t['low'])==d for t,d in zip(sample,y))
    z=[F(t[m])for t in sample]
    checks=metrics(y,z);k=checks[0]
    assert int(v['n'])==len(y) and int(v['pairs'])==k
    for col,u in zip(('C','hit2','random'),checks[-3:]):assert abs(u-F(v[col]))<F('1e-12'),(s,m,col,u,v[col])
    o.append([s,m,len(y),*checks]);computed[s,m]=checks
 assert len(computed)==66
 save('rational.csv','system method n pairs correct tied wrong C Hit2 chance',o,rec)
 for v in aggregate:
    m=v['method'];u=[t for (s,method),t in computed.items()if m==method]
    assert len(u)==int(v['systems']) and sum(t[0]for t in u)==int(v['pairs'])
    vals=[sum(c)/len(c)for c in list(zip(*u))[-3:]]
    assert all(abs(F(v[k])-a)<F('1e-12')for k,a in zip(('C','hit2','random'),vals))
    summary.append([m,v['systems'],v['sources'],v['n'],v['pairs'],*map(fmt,vals)])
 save('Сравнение.csv',['Метод','Систем','Источников','Составов','Пар','C','Hit@2','Случайный Hit@2'],summary,rec,';')
 cols=['Система','Составов','Пар','Разных Dmax','Минимум, мм','Максимум, мм','Максимальные составы','Первоисточник','Статус сечения','Полное H15','C(W)','C(−P)','C(H)','C(RF)','C(H15)','C(частичные)','C(структуры)']
 data=[]
 for t in rows(D/'phases/coverage.csv'):
    s=t['system'];v=[r for r in pred if r['system']==s];y=[F(r['low'])for r in v]
    def display(x):return ('%g'%float(x)).replace('.',',')
    best=' | '.join(r['formula']for r in v if F(r['low'])==max(y))
    scores=[fmt(computed[s,m][4])if (s,m)in computed else '' for m in ['W','negP','H','RF','h15_core','partial_core','structural_core']]
    data.append([s,len(v),t['pairs'],len(set(y)),display(min(y)),display(max(y)),best,v[0]['originating_doi'],t['status'],'да'if t['admitted_h15']=='1'else'нет',*scores])
 save('Системы_14.csv',cols,data,rec,';')
 print('Concordance and tie-resolved first two',len(o),'macro averages',len(summary))
def main(rec=False):
 ce(rec);reserve(rec);results(rec)
if __name__=='__main__':main('--record'in sys.argv)
