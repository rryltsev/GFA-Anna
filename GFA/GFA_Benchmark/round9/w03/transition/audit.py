"""Extract only the new reserve. No predictions. Run in GFA_Benchmark/round9/w03/transition."""
from pathlib import Path as P
from decimal import Decimal as D
import re, json, hashlib, csv, itertools
def fmt(v):
    return format(D(v).normalize(),'f')
def elems(a,b,c):
    assert len({a[0],b[0],c[0]}) == 3 and all(r[1] > 0 for r in [a,b,c])
    assert sum(r[1] for r in [a,b,c]) == 100
    return ''.join(k+fmt(v) for k,v in [a,b,c])
def dump(name, header, rows):
    with open(name,'w',encoding='utf8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)
base=P('../../..')
mask=base/'round8/mining/excluded.txt'
excluded=set(mask.read_text(encoding='utf-8-sig').splitlines())
blocked=set(json.loads(P('blocked.json').read_text()))
assert len(excluded)==762 and len(blocked)==772 and not excluded-blocked
r=[]
yuan='10.3724/SP.J.1037.2011.00074'
for v in ['0.05','0.15','0.3','0.5']:
    z=D(v)
    # [Ni-Ni6Nb(6-z)Agz]Ni3 totals 16 atoms.
    formula=elems(('Ni',D(100)*10/16),('Nb',(6-z)*100/16),('Ag',z*100/16))
    if z==D('0.05'):
        assert formula=='Ni62.5Nb37.1875Ag0.3125'
        kind,di='exact','3'
        where='Yuan 2011 p.1006 §3 Fig.2c z=0.05, p.1007 Table 2, p.1008 Table 3 row 3 & §4'
        note='Dc указан авторами. Это также верхний испытанный диаметр. Всасывание в водоохлаждаемую медную форму. XRD поперечного сечения, Cu Kα. Упоминание 2 мм относится к механике. Tm=1454 К, Tl=1477 К.'
        temp=[919,935]
    else:
        kind,di='bound','<3'
        where='Yuan 2011 p.1006 §3 Fig.2c z='+v
        note='3 мм, всасывание в водоохлаждаемую медную форму. Кристаллические пики XRD в сечении и отсутствие в перечне аморфных составов §3. Верхняя граница при монотонности.'
        temp=['','']
    r.append(['Ag-Nb-Ni',formula,kind,di,'https://www.ams.org.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=19910#page='+('6' if kind=='exact' else '4'),where,note,yuan,*temp])
jiang='10.1016/j.actamat.2023.119064'
Snotes=[
    'На гало метка кубического CuZr, узкий пик не разрешён. При 3 мм выраженные пики.',
    'Узкие пики на гало. При 3 мм выраженные пики.',
    'Гало и слабые узкие пики с маркировкой. При 3 мм выраженные пики.',
    'Множество узких пиков. Дифрактограмма для 3 мм не показана.']
for x,note in enumerate(Snotes,1):
    ct=(100-D(x))/2
    formula=elems(('Cu',ct),('Zr',ct),('S',x))
    r.append(['Cu-S-Zr',formula,'sample','2','https://ars.els-cdn.com/content/image/1-s2.0-S1359645423003956-gr1.jpg',
              'Jiang 2023 §Sample preparation, Fig. 1b'+(',c' if x!=4 else '')+', Fig. 3, S'+str(x)+'.0',
              'Цилиндр 2 мм, XRD. '+note+' Без вывода о Dmax. Пластины 0,5 мм исключены.',jiang,'',''])
for s,f,*_ in r:
    assert s not in blocked and s=='-'.join(sorted(re.findall('[A-Z][a-z]?',f)))
assert len({(f,doi) for s,f,k,d,u,w,n,doi,tg,tx in r})==len(r)
all_rows={}
for s in sorted(set(i[0] for i in r)):
    rows=[z for z in r if z[0]==s]
    ds=[z[3] for z in rows if z[2]=='exact']
    n_strict=sum(a!=b for a,b in itertools.combinations(ds,2))
    assert len(ds)<5
    all_rows[s]={'n':len(rows),'n_exact':len(ds),'n_bound':sum(z[2]=='bound' for z in rows),'n_sample':sum(z[2]=='sample' for z in rows),'strict_numeric_pairs':n_strict}
dump('reserve.csv','system formula kind Dmm url locator note related_doi Tg_K Tx_K',r)
inputs=[mask,P('blocked.json'),base/'round3/transition/Yuan11CN.pdf',base/'round6/transition/NiSb_1.jpg',base/'round6/transition/NiSb_2.jpg',base/'round6/transition/thresholds.tsv',P('Lu2009.pdf'),P('jiang1.jpg'),P('jiang2.jpg'),P('jiang3.jpg'),P('reserve.csv')]
info={'n_excluded':len(excluded),'n_screened':len(blocked),'systems':all_rows,'sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}}
P('audit.json').write_text(json.dumps(info,indent=1))
print(json.dumps(all_rows,indent=1))
