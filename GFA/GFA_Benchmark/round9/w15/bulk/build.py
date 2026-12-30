"""Offline verification for w15. All writes are in the directory of this file."""
from pathlib import Path
from decimal import Decimal
import os,sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import csv,re,json,collections,itertools,hashlib,math,pymupdf as pm
from pathlib import Path
def read(path,sep=','):
 with Path(path).open('r',encoding='utf-8-sig',newline='',errors='replace')as f:return list(csv.DictReader(f,delimiter=sep))
def load(p):return json.loads((D/p).read_text('utf8'))
def pg(n):
 with pm.open(D/(n+'.pdf'))as z:
  return [' '.join(p.get_text().split())for p in z]
def hit(n,s,maxn=5,left=40,right=40):
 for i,p in enumerate(pg(n)):
  m=re.search(s,p,re.I)
  if not m:continue
  print(i+1,p[max(0,m.start()-left):m.end()+right])
  maxn-=1
  if not maxn:break

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def csvout(file,rows):
 with (D/file).open('w',encoding='utf-8-sig',newline='')as out:
  w=csv.DictWriter(out,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def jsout(f,d):(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def chem(z):
 z=''.join(z.split())
 ls=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',z)
 if ''.join(k+n for k,n in ls)!=z:return ()
 return tuple(sorted((k,Decimal(n))for k,n in ls))
def system(z):return '-'.join(k for k,n in chem(z))
def total(z):return sum(n for k,n in chem(z))
downloads=[json.loads(s)for s in (D/'download.jsonl').read_text('utf8').splitlines()]
links={z['name']:z['url'] for z in downloads if z['status']=='ok'}
for z in downloads:
 if z['status']=='ok':assert sha(D/z['name'])==z['sha256'],z['name']
blocked=set(Path('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines())
strict=read('round8/observations.csv')
strict9=set(r['system'] for r in strict)
more=set(r['system'] for r in read('round8/light/excluded.csv'))
assert (len(blocked),len(strict),len(strict9))==(762,120,9)
assert more-blocked==strict9|{'Ag-P-Pt'}
day=read('round8/Резерв.csv',';')
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv') for i in range(2,15)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,82),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))+sorted(Path('round9/w10').glob('*/reserve.csv'))+sorted(Path('round9/w11').glob('*/reserve.csv'))+sorted(Path('round9/w12').glob('*/reserve.csv'))
priorfiles+=sorted(Path('round9/w13').glob('*/reserve.csv'))
priorfiles+=sorted(Path('round9/w14').glob('*/reserve.csv'))
raw=[r for f in priorfiles for r in read(f)if r.get('formula')]
cohort=read('round9/catalog/leads.csv')
proxies=read('data/bulk.csv')
daykey={chem(v['Состав, ат.%'])for v in day}
nightkey={chem(v['Состав, ат.%'])for v in night}
rawkey={chem(v['formula'])for v in raw}
def overlap(f):
 k=chem(f);s=system(f)
 q1=[v['source']+' '+v['row']for v in cohort if v['system']==s and chem(v['formula'])==k]
 q2=[v['source']+' '+v['source_row']for v in proxies if v['system_bulk']==s and chem(v['formula'])==k]
 return dict(system=s,formula=f,masked762=int(s in blocked),strict9=int(s in strict9),old_ag_p_pt=int(s=='Ag-P-Pt'),n_day_system=sum(v['Система']==s for v in day),n_night_system=sum(v['Система']==s for v in night),old_day=int(k in daykey),old_night=int(k in nightkey),old_raw=int(k in rawkey),earlier_proxy='|'.join(q1+q2))

# Fixed local list makes later editing of the general queue irrelevant.
active={int(v['№']):v for v in load('snapshot.json')}
V=[]
K=[]
def book(i,priority,why,where,grid,n,positive,question):
 v=active[i]
 V.append(dict(no=i,doi=v['DOI'],priority=priority,reason=why,url=v['Ссылка'],locator=where))
 K.append(dict(no=i,system=v['Система'],cohort=grid,nominal_count_on_record=n,rod_evidence=positive,new_verified_strict=0,ask=question))
book(47,'Первая очередь',
 'Две основы с добавками <3 ат.%. Из семи добавок вне маски только Mo и Ta. Для каждой нужны ≥5 разных составов. Даже по 1 и 2 ат.% на обеих основах дали бы всего четыре. У той же группы для Nb были и дробные доли. Число испытанных Mo и Ta неизвестно.',
 'APL 88, 101907, Experimental, таблица или XRD по двум основам. Контроль 2005, с. 1000–1001, рис. 2, табл. 1. Обзор 2008, рис. 4.',
 'Cu64Zr36 и Cu61.8Zr38.2, считать Mo и Ta раздельно','?','интервал 1–2 на первой основе без поштучного перечня',
 'Есть ли x=1.5, 2.5 и другие x, стержни при разных Ø, индивидуальные Dc и три неравные пары для каждой добавки? Сравнить режимы двух основ.')
book(9,'Первая очередь',
 '19 символов, 13 вторичных меток, три размера у Jilani. Для одного состава явно виден цилиндр. Все три размера совпадают с округлением метки/0,7. Проверить, было ли ≥5 реально испытанных на предельный Ø составов.',
 'Scripta 88, с. 37–40, методика и подписи к рис. 1, 3a–c, 4b. Jilani, с. 62, табл. 2.12 и с. 70. Табл. S1 [117], строки 837–849.',
 'Mg-rich. Таблица S1 и карта не гарантируют один протокол','13 меток, 19 символов','1 состав явно, 3 по вторичной таблице',
 'Какие символы выражают толщину клина? Где приведены измерения стержней для Mg86Ni10Ca4, Mg84Ni9Ca7 и остальных? Сверить Mg85Ni7.5Ca7.5 и две точки Mg88.')
book(7,'Вторая очередь',
 '7 составов на одной основе, но при 3 мм лишь три гало и четыре отказа. Порог даёт 12 упорядоченных пар без точных Dc. Для 5 чисел нужны меньшие испытанные диаметры и прямое указание предельности. Две верхние кривые требуют отдельной привязки.',
 'JAC 491, с. 513–516, продолжение Results and discussions, рис. 1 и текст после него. Сравнить Lu 2009, рис. 1.',
 '(Ni8Nb5)100−xSbx, не включая x=0 и две другие основы','7','3 из 7 без явных пиков при 3 мм',
 'Есть ли пределы для ≥2 отказов при меньших Ø и максимумы остальных? Каковы Ø у двух верхних кривых Sb1? Сравнить Sb0.2 со спектром Lu.')
book(10,'Вторая очередь',
 '7 ненулевых x с ДСК при 2 мм. Только 4 целых x имеют XRD при 2 мм, три при 3 мм. У S1 при 2 мм виден острый пик. Для S0.5, S1.5 и S2.5 нужны раздельные XRD и измерения меньших цилиндров.',
 'Acta 255, 119064, § Experimental, рис. 1b,c, 2b, 3, 7, дополнительные XRD.',
 '(Cu50Zr50)100−xSx, x=0.5, 1, 1.5, 2, 2.5, 3, 4','7','ДСК у 7, XRD при 2 мм у 4',
 'Есть ли испытания цилиндров <2 мм? Не брать 0,5 мм пластины и частично стекловидные композиты. Проверить позиции отбора проб.')
book(56,'Вторая очередь',
 'Ровно пять x. У Se0.5 известна одна метка 2 мм, у Se1,2,4 не показан успешный стержень при 1 мм. Для Se3 расходятся отметки на двух рисунках. Без Ø менее 1 мм полная пятёрка маловероятна.',
 'Vacuum 239, 114373, методика, рис. 1b и 4c, сравнить CN120210694A §§0086 и 0094.',
 '(Cu50Zr50)100−xSex, x=0.5, 1, 2, 3, 4','5','Se0.5 известен, Se3 спорный',
 'Есть ли пределы при Ø<1 мм и подтверждение сечения для Se3? Совпадают ли образцы с патентом?')
book(58,'Справочно',
 'Cu6Zr5 и Mo или Ta до 2 ат.%. Диаметр 3 мм общий, сетка x отсутствует в аннотации. Таблица последующей работы даёт из этой ссылки только состав с Al. По 1 и 2 ат.% означали бы лишь два состава на систему.',
 'J. USTB 14, с. 39–42, таблица, XRD. Li 2008, PDF с. 4, табл. 1 и PDF с. 5, [9].',
 'Cu6Zr5, отдельные Mo и Ta','?','указан один Ø3 без индивидуального перечня',
 'Есть ли дробное варьирование x, другие размеры и пределы? Не присоединять Cu5Zr6 2008 года, №47 и Cu57Zr38Ta5.')
book(50,'Справочно',
 'Шесть номиналов в родственной работе Wu 2015, стержни 2 мм. Рис. 7b отдельно подтверждает обозначение Zn7. В подписи рис. 2c отмечено 7.5. Нужна проверка повторного использования изображения Zn10 и размеров.',
 'JAC 664, с. 99–108, Experimental и рис. 1, 2b,c, 7b, 8b,e. Wu 2015, рис. 2f.',
 'Cu–Zn–Zr, Zn=1.5, 2.5, 4.5, 7, 10, 14 в сопутствующей работе','6 смежных','размер образцов, без Dc',
 'Есть ли ещё размеры и индивидуальные максимумы? Что именно изображено на рис. 2b,c, где вырезка?')
book(67,'Справочно',
 'Один прослеживаемый Ca60Mg25Ni15. Для 13 мм нужно исключить конус. В последующей работе тех же авторов цилиндры 1–5 мм и конус 6–15 мм.',
 'APL 86, 201912, методика и запись 13 мм. Park 2009, с. 182–183.',
 'Ca-rich, отдельно от Mg-rich','1','геометрия для 13 мм не подтверждена',
 'Были ли испытаны цилиндры на предел, есть ли другие составы?')
book(70,'Справочно',
 'Один Hf55Co25Al20 около 2 мм по Han. Обозначение 2–5 нм касается выделений. Не установлена связь XRD с критическим размером.',
 'JAC 359, с. 198–201, Experimental, рис. 1, 2. Han, с. 59, §4.2.1 [107].',
 'Hf55Co25Al20','1','около 2 мм по диссертации',
 'Какая геометрия, толщина или Ø, достигнут ли предел? Аморфность до термообработки.')
book(71,'Справочно',
 'Один Ni57Ta38P5 без Nb. В центре стержня Ø2 видны острые пики. Остальные с обоими Nb и Ta не тройные.',
 'MSEA 304–306, с. 753–757, получение образцов и рис. 2, 5, 6.',
 'x=40, Ni57Ta38P5','1','Ø2 с пиками',
 'Есть ли отдельное XRD Ø1 и прямой максимум? Не объединять с Ruschel.')
book(72,'Справочно',
 'Один тройной (Ni62Nb38)97S3. Bochtler, с. 34 и 181, воспроизводит ДСК и пишет об увеличении критической толщины без числа. Метка 3 мм Ruschel неопубликованная. Другая основа у Grund.',
 'Scripta 146, с. 73–76, методика и рис. 4. Bochtler, рис. 2.12 и §7.2.',
 '(Ni62Nb38)97S3','1','ДСК без размера',
 'Указаны ли цилиндр, аморфность сечения и фактический предельный диаметр? Отдельно сверить геометрию и слово thickness.')
book(91,'Справочно',
 'Пять записей Al70M20X10 относятся к пяти разным тройкам, по одному составу. Вторичные 0,02 мм вероятно относятся к лентам.',
 'Metall. Trans. A 19, с. 1369–1370, методика и матрица. Inoue 1997, с. 95.',
 'Пять разных Al70M20X10','1 на тройку','вероятно ленты',
 'Подтвердить форму и толщину и источник меток. Другие режимы не смешивать.')
book(8,'Вне строгой выборки',
 'B–Fe–P входит в 762. Пять x на рисунке, только один указанный стеклообразный Fe80B13P7 Ø1,10. При любом чтении не меняет строгий тест.',
 'JNCS 687, 124153, методика и подпись рис. 8a. Дополнительный рис. S1 уже известен.',
 'Fe80BxP20−x, x=4, 8, 12, 13, 16','5','1 при Ø1,10',
 'Только для справки уточнить предельность Ø1,10.')
assert len(K)==len(V)==len(active)==13
csvout('review.csv',V)
csvout('potential.csv',K)
head=Path('round9/w14/Резерв_14.csv').read_text('utf-8-sig').splitlines()[0]
(D/'reserve.csv').write_text(head+'\n',encoding='utf-8-sig')

# Transfer tests. Never interpret a transformed wedge thickness as a measured diameter.
c=read('round9/w10/maps/crossref.csv')
j=read('round9/w03/light/secondary.csv')
C=read('round9/w10/supp/laws.csv')
J={r['formula']:Decimal(r['rod_mm_as_reviewed'])for r in j}
assert len(C)==10 and len(J)==3 and len(c)==13
assert sum(bool(r['match_id']) for r in c)==12
geom=[]
for g,rr in [('117',c),('91',C)]:
 for r in rr:
  f=r['formula']
  z=Decimal(r['label_S1_mm'] if g=='117' else r['Xu_mm'])
  r1=(z/Decimal('.7')).quantize(Decimal('.1'))
  k=J.get(f) if g=='117' else None if r['Dc_mm']=='—' else Decimal(r['Dc_mm'])
  if g=='91':assert z==Decimal(r['Zc_mm']) and z!=k
  if f in J:
   assert k==Decimal(r['Jilani_T2_12_mm'])
   assert k==r1
  geom.append(dict(source_table='S1',ref=g,row=r.get('row',r.get('Xu_row')),formula=f,label_mm=z,known_Zc=r.get('Zc_mm',''),source_check='Jilani T2.12' if g=='117' else 'Laws 2017 T3',listed_rod_mm=k,diagnostic_only_round1_label_div_0p7=r1,match_if_known='' if k is None else int(k==r1),closest_px=r.get('nearest_px',''),map_match=r.get('match_id',''),red_span_px=r.get('red_span',''),new_Dmax=''))
csvout('geometry.csv',geom)
assert sum(k['diagnostic_only_round1_label_div_0p7']>=1 for k in geom if k['ref']=='117')==3
assert sum(k['match_if_known']==1 for k in geom if k['ref']=='117')==3
known9=sum(k['match_if_known']==1 for k in geom if k['ref']=='91')
print('Control [91]: transformed within rounding',known9,'of 9')
# Range compatible with rounded Jilani sizes. Equality at endpoints depends on rounding convention.
def intersection(ref):
 rows=[r for r in geom if r['ref']==ref and r['listed_rod_mm']]
 lo=max(r['label_mm']/(r['listed_rod_mm']+Decimal('.05')) for r in rows)
 hi=min(r['label_mm']/(r['listed_rod_mm']-Decimal('.05')) for r in rows)
 return dict(ref=ref,n=len(rows),inf=float(lo),sup=float(hi),common_interval=bool(lo<hi),inside0p7=bool(lo<Decimal('.7')<hi))
ci=[intersection(r)for r in ['117','91']]
csvout('factor.csv',ci)
print(ci)
# Labeled XRD thresholds under one mold size, excluding the zero addition and other binary bases
Sb=[r for r in read('round6/bounds_verified.csv')if r['system']=='Nb-Ni-Sb' and r['doi']==active[7]['DOI']]
assert collections.Counter(x['threshold']for x in Sb)=={'>=3':3,'<3':4}
pairs=sum(a['threshold']!=b['threshold']for a,b in itertools.combinations(Sb,2))
assert pairs==12
DSC=[r for r in read('round9/w10/maps/DSC_S.csv')if Decimal(r['x_S_at'])>0]
assert len(DSC)==7 and sum(r['XRD_fig1b_mm']=='2' for r in DSC)==4 and sum(r['XRD_fig1c_mm']=='3' for r in DSC)==3
# Formulas for exclusions and ambiguous controls. Exact stoichiometry only. Trace labels in the source are not Dmax.
F=[]
def record(what,forms,why):
 for f in forms:
  assert len(chem(f))==3 and abs(total(f)-100)<Decimal('.00001'),f
  F.append(dict(target=what,**overlap(f),status=why))
record('9',[r['formula']for r in c],'Xu S1 [117], no proven rod Dmax')
record('7',[r['formula'] for r in Sb],'threshold 3 mm')
record('7',['Ni61.38Nb37.62Sb1','Ni58.905Nb40.095Sb1'],'Fig. 1 upper traces, basis and x visible, diameter to check')
record('10',[r['formula']for r in DSC],'DSC, without one-to-one Dmax')
record('56',['Cu49.75Zr49.75Se0.5','Cu49.5Zr49.5Se1','Cu49Zr49Se2','Cu48.5Zr48.5Se3','Cu48Zr48Se4'],'prior Se study and patent, check identity')
record('50',['Cu49.25Zr49.25Zn1.5','Cu48.75Zr48.75Zn2.5','Cu47.75Zr47.75Zn4.5','Cu46.5Zr46.5Zn7','Cu45Zr45Zn10','Cu43Zr43Zn14'],'Wu nominal controls only, attribution to check')
record('67',['Ca60Mg25Ni15'],'check geometry')
record('70',['Hf55Co25Al20'],'Han review')
record('71',['Ni57Ta38P5'],'Fig. 2 central peaks')
record('72',['Ni60.14Nb36.86S3'],'DSC, no numerical Dmax attached')
record('72 contrast',['Ni62Nb36P2'],'different solute! Bochtler p. 182, Fig. 7.1b')
record('91',['Al70Fe20Hf10','Al70Co20Hf10','Al70Ni20V10','Al70Co20Ti10','Al70Cu20Mo10'],'five distinct systems')
record('8',['Fe80B4P16','Fe80B8P12','Fe80B12P8','Fe80B13P7','Fe80B16P4'],'excluded B-Fe-P')
record('47 contrast',['Cu57Zr38Ta5'],'prior patent CN100445413C, threshold for glass fraction, other basis')
record('58 contrast',['Cu50Zr41.7Al8.3','Cu39.7Zr47.1Al13.2'],'Li 2008, different addition, two different bases')
M=[]
for X in ['Nb','Sn','Mo','Si','V','Ag','Ta']:
 s='-'.join(sorted(('Cu','Zr',X)))
 M.append(dict(element=X,system=s,masked762=int(s in blocked),prior9=int(s in strict9),eligible=int(s not in more),new_Dc=0))
assert {r['element']for r in M if r['eligible']}=={'Mo','Ta'}
csvout('elements.csv',M)
NB=[]
for a,b,xx in [('64','36',['1','2','2.5']),('61.8','38.2',['1.5','2.5','3'])]:
 for v in xx:
  x=Decimal(v)
  f='Cu'+str(Decimal(a)*(100-x)/100)+'Zr'+str(Decimal(b)*(100-x)/100)+'Nb'+v
  record('47 contrast',[f],'Nb 2005, not Mo/Ta. Nb masked')
  NB.append(dict(source='Acta Metallurgica Sinica 41 (2005), pp. 1000–1001',fig1_line=3 if a=='64' else 2,basis='Cu'+a+'Zr'+b,x_Nb_at=v,formula=f,rod_mm=3,amorphous_in_text=int(v!=xx[-1]),XRD_displayed_fig2=int(a=='64'),listed_in_Table1=int(v!=xx[-1]),exact_Dc=''))
assert sum(z['listed_in_Table1'] for z in NB)==4 and len(NB)==6
csvout('niobium.csv',NB)
csvout('audit.csv',F)
print('Audit',len(F),'day',len(day),'night',len(night))

def gather(x):
 if isinstance(x,dict):
  for k,t in x.items():
   if k.lower() in ('q','query','поиск','запрос','queries','search_query','prompts','prompt'):
    if type(t)==str:yield t
    elif type(t)==list:
     for n in t:
      if type(n)==str:yield n
      else:yield from gather(n)
   elif isinstance(t,(dict,list)):yield from gather(t)
 elif type(x)==list:
  for n in x:yield from gather(n)
def indexq():
 for pd in ['round6','round7','round8','round9']:
  for p in sorted(Path(pd).glob('**/*')):
   if p.suffix not in ('.csv','.json')or not any(x in p.stem.lower()for x in ('quer','search','поиск','запрос','query','web','term')) or p.stat().st_size>7_000_000:continue
   if 'w15' in p.parts:continue
   try:
    if p.suffix=='.csv':r=read(p,';' if ';'in p.read_text('utf8',errors='ignore')[:85] else ',')
    else:r=json.loads(p.read_text('utf-8-sig',errors='ignore'))
    for t in gather(r):
     if t and len(t)<410:yield(p.as_posix(),t)
   except:pass
priorq=list(indexq())

# Trace independent retrieval paths and document scans
A=[]
for f in sorted(D.glob('unswF*.json')):
 o=load(f.name)
 ss=o['_embedded']['searchResult']
 t=ss.get('_embedded',{}).get('objects',[])
 assert len(t)==min(ss['page']['size'],ss['page']['totalElements']-ss['page']['number']*ss['page']['size'])
 for m in t:
  u=m['_embedded']['indexableObject']
  A.append(dict(file=f.name,query=o['query'],page=ss['page']['number'],uuid=u['uuid'],title=u.get('name',''),access=u['metadata'].get('dcterms.accessRights',[{'value':''}])[0]['value'],url='https://unsworks.unsw.edu.au/entities/publication/'+u['uuid']))
csvout('unsw.csv',A)
ids={r['uuid'] for r in A if 'ultra magnesium-rich' in r['title'].lower()}
assert ids=={load('unsw9.json')['uuid']}
assert load('unsw9bundles.json')['page']['totalElements']==0
assert load('unsw9.json')['metadata']['dcterms.accessRights'][0]['value']=='metadata only access'
assert all('closedAccess' in (D/('desy%d_oai_dc.xml'%i)).read_text('utf8')for i in (10,72))
assert 'Restricted' in (D/'de10_marc.xml').read_text('utf8')
assert '3 mm for Ni62Nb36P2' in pg('sulDNB')[201]
assert 'critical casting thickness' in pg('sulDNB')[200]
assert 'Ni58Nb39S3' in pg('mm26')[0]
assert '3mm' in pg('Cu08')[3] or '4mm' in pg('Cu08')[3]
assert sha(D/'NbAMS.pdf')==sha(D/'NbAMScn.pdf')
papers=[]
for fn in ['ss47','ss47w','ss47q','authorLi08','authorWu08','authorDong08']:
 for r in load(fn+'.json')['data']:
  papers.append(dict(file=fn+'.json',id=r['paperId'],year=r['year'],title=r['title'],doi=(r.get('externalIds')or {}).get('DOI',''),oa_url=(r.get('openAccessPdf')or{}).get('url','')))
csvout('authors.csv',papers)
Ref=[]
for j,doi in enumerate(load('seeds.json')):
 cr=load('cr_%d.json'%j)['message']
 assert doi.casefold()==cr['DOI'].casefold()
 f='s2_%d.json'%j
 a=load(f)if (D/f).exists()else{}
 Ref.append(dict(index=j,doi=doi,title=cr['title'][0],url='https://doi.org/'+doi,metadata='cr_%d.json'%j,linked_papers=f if a else '',refs=len(a.get('references')or[]),cites=len(a.get('citations')or[])))
csvout('references.csv',Ref)
pubs=[]
for i,v in active.items():
 f=f'open{i}.json'
 data=load(f)['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result'] if (D/f).exists()else None
 pubs.append(dict(no=i,doi=v['DOI'],openaire=data['bestaccessright']['@classid']if data else '',description=int(bool(data and data.get('description'))),url=links.get(f,'')))
csvout('access.csv',pubs)
Q=[]
normalize=lambda q:' '.join(q.casefold().split())
P={normalize(q) for _,q in priorq}
for i,s in enumerate(load('search.json')):
 for q in s['q']:
  Q.append(dict(batch=i,query=q,earlier_literal_match=int(normalize(q)in P)))
csvout('queries.csv',Q)
assert len(Q)==len({r['query'] for r in Q})
MATS=[]
for n,url in sorted(links.items()):
 f=D/n
 MATS.append(dict(name=n,source=url,sha256=sha(f),bytes=f.stat().st_size))
for n,u in [('round9/w03/lit/xiamin.pdf','https://doi.org/10.1088/1742-6596/98/1/012015'),('round9/w03/light/Jilani.pdf','https://doi.org/10.26190/unsworks/3985'),('round6/transition/NiSb_1.jpg','https://ars.els-cdn.com/content/image/1-s2.0-S0925838809022592-gr1.jpg'),('round6/transition/GrundDLR.pdf','https://doi.org/10.1063/5.0205058')]:
 MATS.append(dict(name=n,source=u,sha256=sha(n),bytes=Path(n).stat().st_size))
csvout('sources.csv',MATS)
csvout('extra.csv',[dict(no='Отдельное приложение',doi='10.1063/5.0205058',priority='Справочно',reason='Grund, для Ni58Nb39S3 есть критическая толщина 3 мм. Нужны форма, схема и все составы. Первичный текст не указывает, что это диаметр.',url='https://doi.org/10.1063/5.0205058',locator='PDF с. 3 и 6, Supplementary material. MM 26.2, Regensburg 2025.')])
stats=dict(previous_queries=len(priorq),previous_logs=len(set(x for x,y in priorq)),queries=len(Q),literal_repeats=sum(r['earlier_literal_match'] for r in Q),query_groups=len(load('search.json')),seed_doi=len(Ref),n_author_entries=len(papers),n_author_ids=len({r['id']for r in papers}),n_unsw_entries=len(A),n_unsw_ids=len({r['uuid']for r in A}),n_unsw9=sum(r['uuid']in ids for r in A),n_downloads=len(downloads),n_downloads_ok=len(links),n_target=len(V),n_controls=len(F),n_pairs_threshold_Sb=pairs,n_prior9=len(strict9),n_blocked=len(blocked),n_prior_day=len(day),n_prior_night=len(night),n_prior_day_hit=sum(z['old_day']for z in F),n_prior_night_hit=sum(z['old_night']for z in F),n_new_strict=0,n_new_reserve=0)
jsout('summary.json',stats)
print(stats)

