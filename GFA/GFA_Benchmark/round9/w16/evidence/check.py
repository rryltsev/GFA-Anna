"""Offline reserve audit, called with python -B round9/w16/evidence/check.py.
By default only read and compare. --write updates the local audit, never inputs."""
from pathlib import Path
import os,sys,io,hashlib,collections,json,csv,re,itertools
from decimal import Decimal
L=Path(__file__).resolve().parent
B=L.parents[2]
os.chdir(B)
FORM='Состав, ат.%'
SYSTEM='Система'
NUM='Численный Dmax, мм'
BOUND='Граница, мм'
SPEC='Только размер образца, мм'
WC='Приблизительный Dmax'
def read(path,sep=','):
    with open(path,encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp,delimiter=sep))
def csvdata(records):
    buf=io.StringIO(newline='')
    out=csv.DictWriter(buf,fieldnames=list(records[0]),delimiter=';',lineterminator='\n')
    out.writeheader();out.writerows(records)
    return buf.getvalue().encode('utf-8-sig')
def dec(s):return Decimal(str(s).strip().replace(',','.'))
def ru(v):return str(v).replace('.',',')
def key(s):
    raw=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',s)
    assert len(raw)==len({a for a,b in raw})==3 and ''.join(k+t for k,t in raw)==s,s
    z=tuple(sorted((k,dec(t))for k,t in raw))
    assert all(y>0 for x,y in z) and sum(y for x,y in z)==100,(s,z)
    return z
def rank(r):return 'образец' if r[SPEC] else 'граница' if r[BOUND] else 'приблизительное' if r.get(WC)=='да' else 'число'
def counts(t):
    c=collections.Counter(rank(r)for r in t)
    return [c['число'],c['приблизительное'],c['граница'],c['образец']]
def n_pairs(z):return sum(a!=b for a,b in itertools.combinations(z,2))
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(name,b):
    p=L/name
    if '--write'in sys.argv:p.write_bytes(b)
    else:assert p.read_bytes()==b,p
def tab(name,rows):put(name,csvdata(rows))
rn='round9/w15/Ночной_резерв.csv'
rd='round8/Резерв.csv'
stages=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv')for i in range(2,16)]
n=read(rn,';')
d=read(rd,';')
raw=[(i,j,r)for i,p in enumerate(stages,1)for j,r in enumerate(read(p,';'),2)]
assert len(raw)==len(n)==86 and len(d)==29
for (i,j,r),s in zip(raw,n):
    assert all(s[k]==v for k,v in r.items())and (i,j)==(int(s['Этап']),int(s['Строка CSV']))
    assert s[WC]==('да' if s[FORM]=='Ta42Ni40Co18' else 'нет')
assert counts(n)==[12,1,37,36] and counts(d)==[7,0,9,13]
both=n+d
for r in both:
    assert r[SYSTEM]=='-'.join(a for a,b in key(r[FORM]))
    assert sum(bool(r[c])for c in [NUM,BOUND,SPEC])==1 and r['Локатор'] and r['Ссылка'].startswith('https://')
    if r[NUM]:assert dec(r[NUM])>0
    if r[SPEC]:assert dec(r[SPEC])>0
    if r[BOUND]:assert any(z in r[BOUND]for z in ['<','>','≥'])
assert len({key(r[FORM])for r in both})==115

blocked7=set(json.loads(Path("round7/design.json").read_text("utf-8-sig"))['excluded'])
skip={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348','10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
excluded4={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
D06=[r for r in read("data/bulk.csv") if r['source']=='D06' and r['reference'].lower()not in skip and r['system_bulk']not in excluded4]
assert len(D06)==845
subsets={'-'.join(tr)for r in D06 for tr in itertools.combinations(sorted(json.loads(r['composition'])),3)}
blocked=blocked7|subsets
assert len(blocked)==762 and sorted(blocked)==Path('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines()
strict=set(r['system']for r in read('round8/observations.csv'))
ctrl={'Ag-P-Pt'}
assert len(strict)==9 and blocked.isdisjoint(strict|ctrl) and not strict&ctrl
assert blocked|strict|ctrl==set(r['system']for r in read('round8/light/excluded.csv'))

assert (len(blocked7),len(subsets),len(subsets&blocked7),len(subsets-blocked7))==(158,725,121,604)
def sysset(t):return set(r[SYSTEM]for r in t)
sn,sd=sysset(n),sysset(d)
assert len(sn)==43 and len(sd)==7 and len(sn|sd)==47
assert sn&sd=={'Al-Fe-Gd','Co-Ni-Ta','Al-Co-Sm'}
assert not sn&(blocked|strict|ctrl) and sd&(blocked|strict|ctrl)=={'Co-Nb-Ni','Ag-P-Pt'}
assert set(s['system_bulk']for s in D06 if set('Co-Nb-Ni'.split('-'))<=set(json.loads(s['composition'])))=={'Co-Nb-Ni-Zr','Co-Nb-Ni-Sn'}
for r in d:assert (r['Была в обучении или исключена']=='да')==(r[SYSTEM]in blocked)
assert len(read('round8/observations.csv'))==120  # system-level disjointness rules out any identical composition
assert not sysset(both)&strict
assert not sysset(both)&blocked7
rp={'Al-Fe-Gd':'Chen2007','Ag-P-Pt':'US10161018B2','Cu-Zn-Zr':'Wu2015','Co-Nb-Ni':'CN1982495A','Co-Ni-Ta':'CN1982495A','Mg-Sr-Zn':'CN102002648B'}
for i,r in enumerate(d,2):
    r['Серия']=rp.get(r[SYSTEM],'CN1869274A' if 'CN1869274A'in r['Ссылка']else 'Guo2007')
    r['Строка CSV']=str(i)
def subset(t):return [v for v in t if v[SYSTEM]not in blocked|ctrl|strict]
assert len(subset(both))==104
def wave(r):return f"W{int(r['Этап']):02}" if 'Этап'in r else 'R8'
def textnum(r):return ('≈' if r.get(WC)=='да' else '')+ru(dec(r[NUM]))
series=collections.defaultdict(list)
totals=[]
for s in sorted(sn|sd):
    group=[r for r in both if r[SYSTEM]==s]
    units=sorted({r['Серия']for r in group})
    for u in units:
        rows=[r for r in group if r['Серия']==u]
        z=[dec(r[NUM])for r in rows if r[NUM]]
        i,j,k,l=counts(rows)
        v=[dec(r[NUM])for r in rows if rank(r)=='число']
        series[s].append({'Система':s,'Протокол':u,'Источник':rows[0]['Ссылка'],'Чисел без ≈':i,'Приближённых':j,'Границ':k,'Размеров':l,'Строгих пар по числам':n_pairs(v),'Строгих пар с приближённым':n_pairs(z),'Допуск R8':'да' if len(z)>=5 and n_pairs(z)>=3 and subset(rows)else'нет'})
    z=[dec(r[NUM])for r in group if r[NUM]]
    w=[dec(r[NUM])for r in group if 'Этап'in r and r[NUM]]
    v=[t['Чисел без ≈']+t['Приближённых'] for t in series[s]]
    status='В маске 762'if s in blocked else 'Контроль R7'if s in ctrl else 'Вне строгой девятки'
    totals.append({'Система':s,'Статус':status,'Составов R8':sum(r[SYSTEM]==s for r in d),'Составов W01–15':sum(r[SYSTEM]==s for r in n),'Серий':len(units),'Чисел R8':len(z)-len(w),'Чисел W01–15':len(w),'В том числе приблизительных':counts(group)[1],'Границ':counts(group)[2],'Размеров':counts(group)[3],'Максимум чисел по одной серии':max(v),'Чисел без разделения серий':len(z),'Строгих пар без разделения серий':n_pairs(z),'Потолок W01–15':len(w)})
    assert len(z)<=4 and len(w)<=2 and (s in ctrl or len(z)<=3)
ser=[r for s,t in series.items()for r in t]
assert all(r['Допуск R8']=='нет' for r in ser)
assert max(sum(r[SYSTEM]==s and r['Серия']==u and bool(r[NUM]) for r in n)for s,u in set((r[SYSTEM],r['Серия'])for r in n))==1
tab('Системы.csv',totals)
tab('Протоколы.csv',ser)

# Manual, independent readings. Filenames are relative to GFA_Benchmark.
assets={"li":"round9/light/Li08.pdf","jin":"round9/light/GdDyTb1.jpg","chen":"round9/w03/lit/chen1.gif","pt":"round8/precious/Ptag_38.png","pt5":"round8/precious/Ptag_5.png","se":"round9/transition/CN120210694A.pdf","xi":"round9/w02/light/Xi2005.pdf","yuan":"round3/transition/Yuan11CN.pdf","pd":"round9/w04/pd/CN103911562B.pdf","pda":"round8/precious/CN103911562A.pdf","meng":"round3/transition/TaNiCo.pdf","rus":"round9/w06/ni/PS23_DLR.pdf","ho":"round9/w07/rare/hoCN.pdf"}
assets.update(chenAbs='round9/w06/minor/oaire2_2.json',ptpdf='expansion/noble/US10161018.pdf',rus2='round9/w06/ni/RuschelDNB.pdf',jinlog='round9/light/notes.md',jinmeta='round9/light/GdDyTb.json')
doi_hist={r['reference'].lower() for r in D06}
manual=[]
def obs(w,form,mm,citation,identifier,where,method,proof,note,files,level='Предел сверен',approx=False):
    found=[r for r in both if wave(r)==w and key(r[FORM])==key(form)]
    assert len(found)==1,form
    r=found[0]
    assert dec(r[NUM])==dec(mm) and bool(r.get(WC)=='да')==approx
    assert identifier.lower()not in doi_hist
    labs=['../../../'+assets[s.split('#')[0]]+('#'+s.split('#')[1] if '#'in s else '')for s in files.split()]
    for a in labs:assert (L/a.split('#')[0]).is_file()
    m={'Этап':w,'Строка резерва':r['Строка CSV'],'Система':r[SYSTEM],'Состав, ат.%':form,'Dmax, мм':ru(dec(mm)),'Приближённый':'да'if approx else 'нет','Статус сверки':level,'Публикация':citation,'DOI или патент':identifier,'Ссылка':r['Ссылка'],'Локатор':where,'Получение':method,'Проверка структуры':proof,'Ограничение':note,'Серия':r['Серия'],'Локальные материалы от папки evidence':' | '.join(labs)}
    manual.append(m)
li='Всасывание расплава в медные формы разных внутренних диаметров. Цилиндры.'
for re_el,y in [('Pr',5),('Nd',2),('Tb',3),('Dy',3)]:
    caveat='В тексте указана структура образцов ниже предела. Сам предел дан в таблице.'
    if re_el=='Nd':caveat='В строке таблицы напечатано Co22, сумма 102%. Co20 подтверждают заголовок, оба рисунка и §3.1.'
    obs('W01',re_el+'55Al25Co20',y,'Li и др., 2008','10.1016/j.jnoncrysol.2007.08.022',
        'С. 1081, §2, табл. 2, строка '+re_el+'. С. 1082–1083, §3.1, рис. 1–2.',li,
        'XRD Cu Kα. Гало на рис. 1. Столбец dc в табл. 2.',caveat,'li#page=3 li#page=4 li#page=5')
for re_el in ['Tb','Dy']:
    obs('W01',re_el+'55Co17.5Al27.5',8,'Jin и др., 2023','10.1016/j.jnoncrysol.2022.121992',
        '121992, Highlights, Abstract, Experimental, рис. 1, '+('средняя' if re_el=='Tb'else'нижняя')+' кривая.',
        'Всасывание в медную форму по записи W01.',
        'На исходном рис. 1 состав и Ø8 мм у гало XRD.',
        'На рисунке указан Ø. Критичность и метод описаны в W01 по открытой части статьи. Локальной копии этих абзацев не найдено. С Li не объединять.',
        'jin jinlog jinmeta','Сверен Ø, предельность по W01')
obs('W01','Cu49.75Zr49.75Se0.5',2,'Патентная заявка, пример 1','CN120210694A',
    'С. 6–8, §§0062–0067, 0085–0087, 0094–0095. Рис. 3–5.',
    'Ввод расплава в медную форму. Стержень Ø2 × 4 мм для сжатия.',
    'Для объёмного образца XRD и электронная дифракция. Критический размер 2 мм в §0086.',
    'Критический размер и цилиндр связаны по примеру 1. Другие Se дают границы. Не дублировать по статье Xu.',
    'se#page=6 se#page=7 se#page=8')
obs('W02','Mg65Cu25Sm10',5,'Xi и др., 2005','10.1016/j.intermet.2004.10.003',
    'С. 638–640, §2, рис. 1, табл. 1, строка Sm.',
    'Инжекция в медную форму, серия стержней Ø0,5–8 мм.',
    'Sm 5 мм на XRD и Dc=5 в таблице. Размер 1 мм у ДСК относится к термопараметрам.',
    'В §2 встречается Cu20, сумма 95%. Заголовок табл. 1 и шкала рис. 1 дают Cu25. Перечень RE в подписи рис. 1 пропускает Sm, но сама кривая подписана.',
    'xi#page=1 xi#page=2 xi#page=3')
obs('W03','Ni62.5Nb37.1875Ag0.3125',3,'Yuan и др., 2011','10.3724/SP.J.1037.2011.00074',
    'С. 1006, §3, рис. 2c, z=0,05. С. 1008, табл. 3, строка 3 и пояснение Dc.',
    'Всасывание в водоохлаждаемую медную форму, стержни Ø2–3 мм.',
    'XRD Cu Kα поперечного сечения при Ø3. Авторы обозначили число как критический диаметр.',
    'Верхний испытанный Ø. Разрушение стеклообразного состояния при большем Ø не показано. Механические измерения не служат пределом.',
    'yuan#page=4 yuan#page=6')
obs('W04','Pd78Si16.5Co5.5',3,'Патент, пример 12','CN103911562B',
    'B, PDF с. 8, §0069, строка 12. A, с. 5–7, §§0031–0032, 0057–0058, 0068.',
    'Инжекция расплава газом в медную форму для стержней.',
    'По общей процедуре XRD Cu Kα сечения. dc=3 мм для примера 12, Tg=376 °C.',
    'У №12 нет отдельной рентгенограммы. №11 с Ni относится к иной химии. Публикации A и B одна серия.',
    'pd#page=8 pda#page=5 pda#page=6 pda#page=7')
obs('W05','Ta42Ni40Co18',2,'Meng и др., 2011','10.1016/j.jnoncrysol.2011.01.020',
    'С. 1787, аннотация и §2. С. 1788, §3 и рис. 1a, средняя кривая, рис. 1b.',
    'Аргон и всасывание в медную форму.',
    'Ø2 мм с гало XRD и ДСК. У соседних Co16 и Co20 при Ø2 есть кристаллические пики.',
    'В абзаце о Ta42Ni40Co18 написано «около 2 мм». В аннотации 2 мм. Проверка следующего диаметра не показана. Не считать точным числом.',
    'meng#page=2 meng#page=3','Приближённый предел',True)
obs('W06','Ni59.2Ta38.8P2',2,'Ruschel и др., 2023','10.1016/j.actamat.2023.118968',
    'С. 2–3, §§2.1–2.2, 3.1. С. 6, табл. 1, последняя строка. С. 7, рис. 5a, y=38,8. С. 10, §4.',
    'Всасывание в водоохлаждаемую медную форму. Цилиндр подтверждён в диссертации, с. 57, 78, 117.',
    'Предельный Ø по лабораторной XRD сечения, 2 мм. В §4 сказано о диаметре, хотя заголовок таблицы говорит о толщине.',
    'С. 2 и 3 расходятся по включению границы 2 мм. Диссертация, с. 211–212, рис. 7.8a, показывает слабую кристаллизацию для того же состава в другом исследовании. Тождество отливок неизвестно.',
    'rus#page=6 rus#page=7 rus#page=10 rus2#page=87 rus2#page=108 rus2#page=147 rus2#page=242')
obs('W07','Co68Ho2B30','1.5','Патент, пример 3','CN110938785B',
    'С. 6, §§0046–0056. С. 7, §§0062–0064. С. 8–9, §§0105–0108, табл. 1, строка 3.',
    'Давление газа, индукционный нагрев и впрыск в медную форму.',
    'Ø1,5 мм в §0064, критический размер в табл. 1. Tg=551 °C, ΔTx=29 °C.',
    'Процедура XRD по отсылке к примеру 1. Для Ho отдельная кривая не опубликована.',
    'ho#page=6 ho#page=7 ho#page=8 ho#page=9')
abstract=json.loads(Path(assets['chenAbs']).read_text('utf8'))['response']['results']['result'][44]['metadata']['oaf:entity']['oaf:result']
txt=' '.join(abstract['description']['$'].split())
assert 'Gd 65 Fe 20 Al 15 , Gd 65 Fe 15 Al 20 and Gd 70 Fe 15 Al 15' in txt and 'copper mold casting method with the maximum diameters of 2, 1 and 1 mm, respectively' in txt
assert '10.1016/j.jallcom.2006.09.064' in str(abstract)
for lab,form,y in [('a','Gd65Fe20Al15',2),('b','Gd65Fe15Al20',1),('c','Gd70Fe15Al15',1)]:
    obs('R8',form,y,'Chen и др., 2007','10.1016/j.jallcom.2006.09.064',
        'С. 199–203, первое предложение аннотации и рис. 1'+lab+'. Локальная запись OpenAIRE 45, поле description.',
        'Литьё в медную форму, цилиндры.',
        'В авторской аннотации максимумы 2, 1 и 1 в порядке составов. На рис. 1 обозначены составы и гало XRD.',
        'На самом рис. 1 диаметров нет. Рис. 3 с магнитными измерениями при Ø1 не заменяет максимумы.',
        'chenAbs chen')
for number,form,y in [(12,'Pt63.5Ag13.5P23','0.5'),(13,'Pt62.6Ag12.9P24.5','0.5'),(14,'Pt61.8Ag12.2P26',1),(15,'Pt61.3Ag11.7P27','0.5')]:
    obs('R8',form,y,'Патент, пример '+str(number),'US10161018B2',
        'PDF с. 37, столбец 15. С. 38, табл. 3, №'+str(number)+'. С. 5, рис. 3.',
        'Закалка в воде кварцевой трубки с расплавом, стенка 0,5 мм.',
        'Таблица критических Ø. Полностью аморфный стержень обозначен пустым кружком, выше по Ø показана кристаллизация.',
        'Проверочный ряд R7. Крайние №11 и 16 имеют только <0,5. Перепубликация A1 не отдельный опыт.',
        'ptpdf#page=37 ptpdf#page=38 ptpdf#page=5','Контроль R7, предел сверен')
assert len(manual)==20 and len(set(x[FORM]for x in manual))==20 and set(r[FORM]for r in both if r[NUM])==set(x[FORM]for x in manual)
tab('Числа.csv',manual)

# Independent check against the published per-system aggregation only after reconstructing all rows.
oldpath='round9/w15/Предел_по_системам.csv'
old=read(oldpath,';')
assert len(old)==len(totals)==47 and len(ser)==65
assert len(set((r[SYSTEM],r['Серия'])for r in n))==57
assert counts(subset(both))==[15,1,44,44]
assert counts([r for r in subset(both)if r[SYSTEM]!='Co-Ni-Ta'])==[15,0,44,33]
for t in totals:
    s=t[SYSTEM]
    check=next(r for r in old if r[SYSTEM]==s)
    wn=[r for r in n if r[SYSTEM]==s]
    x=collections.Counter(r['Серия'] for r in wn if r[NUM])
    keymap={'Строк R8':'Составов R8','Чисел R8':'Чисел R8','Строк за ночь':'Составов W01–15','Чисел за ночь':'Чисел W01–15','Верхняя оценка числа номиналов с Dmax без разделения серий':'Чисел без разделения серий'}
    for k,v in keymap.items():assert int(check[k])==t[v]
    assert int(check['Максимум чисел в серии за ночь'])==max([0]+list(x.values()))
    assert int(check['Серий за ночь'])==len(set(r['Серия'] for r in wn))
    assert int(check['Границ за ночь'])==counts(wn)[2]
    assert int(check['Размеров за ночь'])==counts(wn)[3]
    assert int(check['Строк W15'])==sum(wave(r)=='W15' for r in wn)
    assert (check['Исключена по истории или отдельному решению']=='да')==(s in blocked|strict|ctrl)
assert len({r[SYSTEM] for r in n if r[NUM]})==11
# The next two tests are upper bounds only. Bounds and sample sizes never become diameters.
for s,expected in [('Ag-P-Pt',(4,0,2,0)),('Al-Fe-Gd',(3,0,0,1)),('Co-Ni-Ta',(0,1,0,11)),('Al-Co-Sm',(0,0,7,4)),('Cu-Se-Zr',(1,0,4,0)),('Fe-Ga-Nd',(0,0,3,2))]:
    assert tuple(counts([r for r in both if r[SYSTEM]==s]))==expected
assert len({r[SYSTEM]for r in subset(both)})==45
assert max(r['Строгих пар по числам']for r in ser if r[SYSTEM]not in blocked|ctrl)==2
assert sum(v['Строгих пар по числам']for v in ser)==5
assert {v['Система'] for v in ser if sum(v[k] for k in ['Чисел без ≈','Приближённых','Границ'])>=5}=={'Ag-P-Pt','Cu-Se-Zr','Al-Co-Sm'}
# Store expected file hashes with no network or write on a default invocation.
required={str(p).replace('\\','/') for p in stages}|set(assets.values())|{rn,rd,oldpath,'round8/mining/excluded.txt','round8/light/excluded.csv','round8/observations.csv','round8/protocol.json','round7/design.json','data/bulk.csv','round8/Резерв.csv'}
for fname in ['notes.md','check.py','Числа.csv','Системы.csv','Протоколы.csv']:
    required.add((L/fname).relative_to(B).as_posix())
for href in re.findall(r'\]\((?!https?://)([^)]+)\)',(L/'notes.md').read_text('utf8')):
    href=href.split('#')[0]
    target=(L/href).resolve()
    assert target.is_file() or (target==L/'Хеши.csv' and '--write'in sys.argv),href
    if target.name!='Хеши.csv':required.add(target.relative_to(B).as_posix())
tab('Хеши.csv',[{'Файл от GFA_Benchmark':p,'SHA256':digest(p)}for p in sorted(required)])
print('R8 = 7 + 0 + 9 + 13. W01-15 = 12 + 1 + 37 + 36.')
print('115 unique, 47 systems, 65 system/protocols, 20 numeric incl. one approximate. 47/47 W15 comparisons passed.')
print('104 rows in 45 systems after historical and control masks. No series meets R8 criteria.')
print('Verified',len(required),'files.', 'Wrote local reports.'if '--write'in sys.argv else 'Read only.')

