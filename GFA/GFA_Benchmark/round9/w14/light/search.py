"""Offline verification for w14. All writes are in the directory of this file."""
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
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv') for i in range(2,14)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,82),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))+sorted(Path('round9/w10').glob('*/reserve.csv'))+sorted(Path('round9/w11').glob('*/reserve.csv'))+sorted(Path('round9/w12').glob('*/reserve.csv'))
priorfiles+=sorted(Path('round9/w13').glob('*/reserve.csv'))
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
allprior=['round9/w13/series/network.csv','round9/w12/alloys/network.csv','round6/light/openalex.csv','round8/light/index.csv','round8/mining/catalog.csv','round9/w06/minor/index.csv','round9/w08/union.csv','round9/w09/union.csv','round9/w09/rare/network.csv','round9/w10/supp/literature.csv','round9/w03/lit/citations.csv','round9/w07/light/citing.csv','round9/w11/lanthanides/network.csv','round9/w11/abstracts.csv']
import unicodedata
def norm(s):
 return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKC',s.lower())) if s else ''
old_doi=set();old_title=set()
catalog={}
def addrecord(d,t,p,extra=None):
 if not t:return
 d=(d or'').lower().replace('https://doi.org/','')
 k=d or norm(t)or t
 r=catalog.setdefault(k,dict(doi=d,title=t,prior=[],source=[],pdf='',abstract=''))
 if p in allprior:
  old_doi.add(d);old_title.add(norm(t))
  if p not in r['prior']:r['prior'].append(p)
 else:
  if p not in r['source']:r['source'].append(p)
 if extra:
  for x in ('pdf','abstract'):
   if extra.get(x):r[x]=extra[x]
for p in allprior:
 for r in read(p):addrecord(r.get('doi')or(''if not r.get('key','').startswith('10.')else r.get('key','')),r.get('title'),p)
def syms(t):
 # full element tokens in nominal at.%, parentheses, stacked formulae and names (case sensitive)
 return sorted(set(re.findall(r'(?<![a-z])(?:Al|Sn|Mg|Cu|Ca|Sr|In|Li|Na|Sb|Bi|Pb|Au|Ag|Pd|Pt|Ba|Yb|La|Na|Ga|Co|Y|Ge|Pr|Nd|Ce|Ti|Ni|Zr|Zn|Mn|Fe|Ta|Nb|V|Hf|W|Cr|Mn|Ir|Os|Pt|Er|Tb|Si|Gd|Mo|Lu|Ho|Sc|Dy|Sm|Be|Hg|Cd|Ru|P|B|C|S)(?![a-z])',t.replace('–','-').replace('−','-').replace('，',','))))
def light(t):
 s=set(syms(t))
 return s&set('Sn Mg Ca Sr In Li Na Bi Pb Ba Yb La Cd Zn Hg Ga'.split()) or re.search('magnesium|alkaline|alkali|calcium|strontium|lanthanum|barium|tin.based|indium|solder|sodium|lithium|zinc.based|ytterbium|fusible',t,re.I)
def metal(t):return re.search('bulk|amorphous|metallic|glass.form|forming ability|vitrifi|non.crystal|glassy',t,re.I)
def maybe(t):return metal(t) and light(t)and not re.search('oxide|phosphate|ribbon|glaze|crystal.glass|cuprate|spin glass|spinglass|chalcogen|silicate|ceramic|silica|quenching wheel|Li.ion|superconduct',t,re.I)
def pstatus(t):
 u=syms(t)
 if len(u)==3:return 'blocked'if '-'.join(u)in more else 'free'
 if len(u)==4:return 'four'
 if len(u)>4:return 'multi'
 return 'other'

def nadd(r,p):
 if not r:return
 d=(r.get('externalIds')or{}).get('DOI')
 u=(r.get('openAccessPdf')or{}).get('url')
 addrecord(d,r.get('title'),p,dict(pdf=u))
for p in sorted(D.glob('s2_*.json')):
 z=load(p.name);nadd(z,p.stem)
 for rel in ('citations','references'):
  for a in z.get(rel)or[]:nadd(a,p.stem+':'+rel)
for p in sorted(D.glob('au_*.json'))+sorted(D.glob('bulk_*.json')):
 for a in load(p.name)['data']:nadd(a,p.stem)
for p in sorted(D.glob('cr_*.json')):
 z=load(p.name)['message']
 addrecord(z.get('DOI'),z.get('title',[''])[0],p.stem)
 for a in z.get('reference')or[]: addrecord(a.get('DOI'),a.get('article-title'),p.stem+':refs')
datacite={r['id'].lower():r['attributes']for r in load('ETHauthor.json')['data']+[load('Jilani_meta.json')['data']]}
for d,v in datacite.items():addrecord(d,v['titles'][0]['title'],'DataCite')
def isold(r):return bool(r['prior']or(r['doi'] and r['doi']in old_doi)or norm(r['title'])in old_title)
select=[r for r in catalog.values()if r['source']]
new=[r for r in select if not isold(r)]

seedrows=[]
for i,doi in enumerate(load('seeds.json')):
 z=load(f's2_{i}.json')if (D/f's2_{i}.json').is_file()else{}
 x=load(f'cr_{i}.json')['message'] if(D/f'cr_{i}.json').is_file()else{}
 if z.get('externalIds',{}).get('DOI'):assert doi.lower()==z['externalIds']['DOI'].lower(),(i,doi)
 if x and doi.lower()!=x['DOI'].lower():
  assert norm(x["title"][0])==norm(z["title"])
 seedrows.append(dict(id=i,url='https://doi.org/'+doi,crossref_doi=x.get('DOI',''),title=z.get('title')or x.get('title',[''])[0],year=z.get('year')or x.get('published',{}).get('date-parts',[['']])[0][0],s2=int(bool(z)),crossref=int(bool(x)),n_cited_by_found=len(z.get('citations')or[]),n_refs_found=len(z.get('references')or[]),oa_url=(z.get('openAccessPdf')or{}).get('url','')))
 if not seedrows[-1]['title']:
  m=datacite[doi.lower()];seedrows[-1]['title']=m['titles'][0]['title'];seedrows[-1]['year']=m['publicationYear']
csvout('seeds.csv',seedrows)
def netrow(i,r):
 t=r['title']
 return dict(id=i,doi=r['doi'],title=' '.join(t.split()),link=r['pdf'],source='|'.join(r['source']),prior_title_or_doi=int(isold(r)),initial_index='|'.join(r['prior']),Mg_Ca_Yb_search=int(bool(metal(t)and(set(syms(t))&{'Mg','Ca','Yb'} or re.search('magnesium|calcium|ytterbium',t,re.I)))),elements_in_title='-'.join(syms(t)),guess_only=pstatus(t))
net=[netrow(i,r)for i,r in enumerate(select)]
csvout('network.csv',net)
qs=[dict(block=i,query=s,returned_headings=len(a['hits'])) for i,a in enumerate(load('search.json')) for s in a['q']]
csvout('queries.csv',qs)
def src(i):return seedrows[i]['url']

primary=read(D/'L17.csv')+read(D/'S17.csv')
xr=read(D/'XRD.csv')
strictw=read(D/'readings_strict.csv')
strictw_key={chem(v['formula'])for v in strictw}
assert len(strictw_key)==57
flags=[
 ('S17',3,10,'1.0','Флаг внутреннего противоречия, проверить также без строки. Ø XRD больше Dc.'),
 ('S17',3,12,'','Прочерк в столбце Dc. Снимок Ø1.5 не определяет Dc.'),
 ('L17',4,4,'>=4.0','Диаметр 4 назван критическим. R7 использует нижнюю границу по диапазону испытаний 1–4.'),
 ('L17',4,14,'1.0','Последняя строка таблицы включена.'),
 ('L17',2,11,'','Прочерк. Состав в пятой кривой не соответствует № 12.'),
 ('L17',2,12,'1.5','Установленный Dc для отдельной соседней строки.'),
 ('L17',2,1,'','Сумма 99.8. В XRD иной Mg, Ø1.5.'),
 ('S17',2,6,'','Сумма 99.5 в таблице. Не исправлять до Cu40.9.')
]
bad=[]
for pid,t,i,status,note in flags:
 v=next(v for v in primary if (v['paper'],v['table'],v['row'])==(pid,str(t),str(i)))
 f=v['formula']
 r=next((r for r in xr if r['paper']==pid and r['formula']==f),{})
 if (pid,t,i)==('L17',2,1):r=xr[5]
 in_strict=chem(f) in strictw_key
 assert in_strict==bool(status and not status.startswith('>'))
 p=src(int(pid=='L17'))
 loc=f"p. {v['page']}, Table {t}, #{i}"
 loc2=f"p. {r['page']}, Fig. {r['fig']}, #{r['trace']}"if r else''
 bad.append(dict(source=p,locator=loc,formula=f,Zc=v['Zc'],Dc=v['Dc'],fig_locator=loc2,fig_formula=r.get('formula',''),XRD_rod=r.get('rod_diameter',''),R7=status,R8=int(in_strict),note=note))
csvout('conflicts.csv',bad)
audit=[]
for f in ['Ca57Mg25Cu18','Ca48Mg25Cu27','Ca40Mg25Cu35','Mg65Cu25Yb10','Mg58.5Cu30.5Gd11','Mg60.5Cu28.5Gd11','Mg62.5Cu26.5Gd11','Mg64.5Cu24.5Gd11','Ca55Mg20Zn25','Ca65Mg10Zn25','Mg61Cu28Gd11','Mg65Cu25Y10','Mg70Al15Ga15','Mg70Ga15Zn15','Mg65Ni20Nd15','Mg62.9Zn32.3Ca4.8','Mg60Zn35Ca5','Ca10Mg80Ga10','Ca10Mg75Ga15','Ca10Mg70Ga20','Ca10Mg60Ga30','Ca10Mg50Ga40','Mg85Cu5Y10','Mg85Ni5Y10','Mg78Zn17Ga5','Mg76Zn15Ga9','Mg77Zn10Ga13','Mg69Zn20Ga11']:
 assert total(f)==100
 audit.append(overlap(f))
csvout('audit.csv',audit)
m=read(D/'acta_controls.csv')
assert len(m)==12 and all(x['closest']==('1.0'if x['T3_row']=='10'else'<1')for x in m)
# Safeguard against migration of figure diameters into the strict sample.
assert next(r for r in strictw if chem(r['formula'])==chem('Yb50Mg30Cu20'))['Dmm']=='1.0'
reference=(D/'../../w13/independent/reserve.csv').read_text('utf-8-sig').splitlines()[0]
(D/'reserve.csv').write_text(reference+'\n',encoding='utf-8-sig')

import html
records=[]
def log(i,locator,asset,what,comment,kind='secondary'):
 url=src(i)if type(i)==int else links.get(i,i)
 local=(D/asset)if asset else None
 if asset:assert local.is_file(),asset
 assert url.startswith('https://')
 records.append(dict(url=url,locator=locator,asset=asset,scope=what,status=kind,decision=comment))
log(0,'p. 193 Table 3, p. 194 Fig. 4b','ETHActa.pdf','Cu-Mg-Yb','Шаг 0,5. № 10 конфликт с XRD. Проверена карта, запись в conflicts.csv.','primary')
log(1,'pp. 5–7 Tables 2–4, Methods p. 9','ETHNature.pdf','Ag-Mg-Yb, Ca-Mg-Pd, Mg-Pd-Yb','14-й численный предел Mg-Pd-Yb находится на верхней границе испытаний 1–4.','primary')
log('PMC.pdf','Tables 1–4','PMC.pdf','Laws 2017','Текст проверен по ETH и локальной копии с обложкой. Та же статья.','copy')
log('EU.txt','JATS table-wrap/tbody','EU.txt','Laws 2017','47 из 47 совпадений таблиц.','copy')
log('PMC.txt','JATS table-wrap/tbody','PMC.txt','Laws 2017','47 из 47 совпадений таблиц.','copy')
log(2,'reference 18','cr_2.json','Mg-Ni-Yb','Указание на неопубликованное исследование ETH. Чисел в ссылке нет. Это другая тройка, не Mg-Pd-Yb.','index')
log(3,'pp. 160–163, PDF 186–189, Table 5.5','../../w03/light/Jilani.pdf','Ca-Mg-Pd, Mg-Pd-Yb','Клины и оценка по формуле 4.1. Иная концентрация Mg.','primary')
log(4,'PDF 104, references','../../w03/light/Shamlaye.pdf','Mg-based','Работа 2013 о композитах предшествует статьям 2017. Совпадающего набора не выявлено.','primary')
log('ETHauthor.json','creator Shamlaye','ETHauthor.json','Варианты ETH Zürich','4 DOI, единственная найденная здесь диссертация UNSW 2013.','index')
log('grant1.html','153103, outputs, Euromat 17.09.2017','grant1.html','Cu-Mg-Yb','Доклад о широкой области составов. Указаны название и мероприятие, таблица недоступна.','index')
log('grant1.html','153103, outputs, MRS Boston 27.11.2016','grant1.html','Mg–драгоценные металлы','Выступление о пластичности. Диаметры при отдельных составах не приведены.','index')
log('grant1.html','153103, outputs, Euromat Warsaw 21.09.2015','grant1.html','Mg-Ag-Y-(Cu)','Название соответствует смежной работе 2021. Оснований разделять опыты нет.','index')
log('pri9.pdf','p. 42, Track 9, B-2, 05.08.2016 13:35','pri9_42.jpg','Mg-based','Shamlaye, Laws, Löffler. Приглашённый доклад, в программе чисел нет.','index')
log('pri8.pdf','PDF 44, p. xlvi, entry 3221','pri8_44.jpg','Композиты','Shamlaye, Laws, Ferry. Оглавление, без чисел.','index')
log('MRS16.pdf','PDF 4, MB4.10.10','MRS16_4.jpg','Ca-Cu-Mg','Naeem и соавт. Ca75−xMg25Cux, x=18,27,35. Только три состава, нет Dc, маска 762.','abstract')
log(10,'Fig. 1a,b','YbAg21_gr1.jpg','Mg-Zn-Yb-Ag','Mg70−xZn28YbxAg2, x=2,4,6,8, только четверные.','figure')
log(16,'Fig. 1a,b','YbAg22_gr1.jpg','Mg-Zn-Yb-Ag','Четыре позиции Yb2…8, на панели b Ø3 и видны пики. По подписи панели точные доли всех компонентов установить нельзя. Тройная основа не подтверждена.','figure')
log(15,'Fig. 1, Results','Tsarkov_gr1.jpg','Cu-Mg-Yb','По тексту Mg65Cu25Yb10 в лентах. 8 кривых на рисунке без диаметра.','figure')
log(17,'Crossref title','cr_17.json','Mg-Ni-Gd-Yb-Ag','Пять компонентов в названии. Текст SSRN 403. Убедительных данных о тройном контроле нет.','index')
log(18,'Experimental, Fig. 1','X26_gr1.jpg','Cu-Gd-Mg','Mg89−xCuxGd11, x=30.5,28.5,26.5,24.5. Ø8/8/8/6 на XRD сечений конуса 4–12. Не серия цилиндров, маска 762.','figure')
log(19,'pp. 2–3, Table 1 and Fig. 1','mdpi_3.jpg','Ca-Mg-Zn-(Ag/Nd/Yb)','Контроль Mg62.9Zn32.3Ca4.8 исключён. Остальные четверные. Карта по ссылке 9.','primary')
log(20,'Experimental, Fig. 1','Ringer18_gr1.jpg','Ca-Mg-Zn-(Yb)','Пластины 10×10×1. Без Yb два состава под маской. На нижней кривой отмечен CaO.','figure')
log(21,'Fig. 2','Thermo18_gr2.jpg','Cu-Gd-Mg и Cu-Mg-Y','Две тройки из маски 762 и два четверных состава с Ag.','figure')
log(13,'Table 1, lines 1–9','review.html','Mg alloys','В таблице из троек для стержней только Ca-Mg-Zn, Mg-Nd-Ni охарактеризована на лентах.','secondary')
log(22,'Fig. 1','AlGa09_gr1.jpg','Al-Ga-Mg','На кривой Mg70Al15Ga15. Нет критических размеров.','figure')
log('https://www.academia.edu/18791129/Corrosion_properties_of_glassy_Mg70Al15Ga15_in_0_1M_NaCl_solution','Methods, melt spinning','open.json','Al-Ga-Mg','Образцы получены спиннингованием в виде лент при 25–30 м/с.','text')
log(23,'Abstract, Crossref','cr_23.json','Ga-Mg-Zn','Расчёт молекулярной динамики.','abstract')
log(25,'Fig. 1c,d','Laser23_gr1.jpg','Ca-Mg-Zn-(Y)','Порошок и образцы после печати. Тройка в маске.','figure')
log(27,'pp. 3–4, 10, Table 1, §2.2, Fig. 5','Ga24.pdf','Ga-Mg-Zn','16 слитков Ø50×20. Для аморфизации только № 4, 8, 9, 13, спиннингование 12/25 м/с, XRD лент.','primary')
log(28,'Experimental and conclusions','cr_28.json','Ca-Ga-Mg','По фрагментам издателя Ca10Mg90−xGax, x=0,10,15,20,30,40. После удаления бинарной 5 составов, применено одновалковое спиннингование.','text')
log(29,'Cited as #58 by 10.3390/jfb15090275','cr_29.json','Ga-Mg-Zn','Вторичное упоминание Mg0.7Zn0.3−xGax. В доступных материалах Dc и стержни не подтверждены.','index')
csvout('status.csv',records)

pending=[
 (2,'См. ссылку 18','Публикация про Mg–Ni–Yb указана как неопубликованная, DOI родительской статьи не заменяет исходник.'),
 (17,'Низкий','В заголовке пять компонентов. Тройной ряд не выявлен.'),
 (22,'Снять','В доступном тексте речь о лентах.'),
 (27,'Снять','16 сплавов в таблице, XRD по четырём лентам.'),
 (28,'Снять','Пять тройных составов, одновалковая закалка.'),
 (29,'Низкий','Электронные свойства Ga-Mg-Zn. Не установлено наличие отливок стержней.'),
]
csvout('doi_candidates.csv',[dict(doi=seedrows[i]['url'].split('doi.org/')[1],title=seedrows[i]['title'],url=src(i),status='Не добавлять',priority=p,note=n)for i,p,n in pending])
items=[]
for name,href in links.items():
 f=D/name
 items.append(dict(filename=name,url=href,nbytes=f.stat().st_size,sha256=sha(f)))
for name,href in [('../../w03/light/Jilani.pdf',src(3)),('../../w03/light/Shamlaye.pdf',src(4))]:
 f=D/name
 items.append(dict(filename=name,url=href,nbytes=f.stat().st_size,sha256=sha(f)))
csvout('sources.csv',items)
for t in records:
 if t['asset']:assert (D/t['asset']).is_file()
# Additional controls. No predictions or responses outside the published tables.
r7=read('round7/observations.csv')
for k in bad:
 q=[v for v in r7 if chem(v['formula'])==chem(k['formula'])]
 if not k['R7']:assert not q
 else:
  assert len(q)==1
  if k['R7'].startswith('>='):assert q[0]['Dmm']=='>=4'
  else:assert Decimal(k['R7'])==Decimal(q[0]['Dmm'])
assert len(read(D/'readings.csv'))==58
assert len(primary)==79 and len(xr)==35
sums=[]
for sysname,expect in {'Ag-Mg-Yb':(7,12),'Ca-Mg-Pd':(9,29),'Mg-Pd-Yb':(13,32),'Cu-Mg-Yb':(28,310)}.items():
 w=[r for r in strictw if r['system']==sysname]
 un=sum(Decimal(a['Dmm'])!=Decimal(b['Dmm'])for a,b in itertools.combinations(w,2))
 assert(len(w),un)==expect
 sums.append(dict(system=sysname,n=len(w),unequal_pairs=un))
csvout('strict_counts.csv',sums)
assert len(load('THS.json')['data'])==1
assert len(load('ETHauthor.json')['data'])==4
assert not [i for i in [0,1] if load(f'cr_{i}.json')['message'].get('update-to')]
review=(D/'review.html').read_text('utf8')
tbl=re.findall(r'(?is)<table[^>]*>(.*?)</table>',review)[0]
trows=re.findall(r'(?is)<tr[^>]*>(.*?)</tr>',tbl)[1:]
assert len(trows)==9
clean=lambda x:html.unescape(re.sub(r'<[^>]*>','',x)).strip()
revrows=[]
for ix,x in enumerate(trows):
 cells=[clean(c)for c in re.findall(r'(?is)<td[^>]*>(.*?)</td>',x)]
 assert len(cells)==5
 revrows.append(dict(locator='Table 1 #'+str(ix+1),source=src(13),family=cells[0],size=cells[2],reference=cells[-1]))
csvout('review_index.csv',revrows)
data=dict(network=len(net),new_titles_or_doi=len(new),prior_indices=len(allprior),queries=len(qs),query_blocks=len(load('search.json')),seed_doi=len(seedrows),assets=len(items),initial_sources=len(records),all_checks=len(audit),night=len(night),day=len(day),masked=len(blocked),n_strict=sum(r['n']for r in sums),pairs=sum(r['unequal_pairs']for r in sums),new_strict=0,reserve=0)
jsout('summary.json',data)
print(data)

# Check the 24 reported diameters from the related dissertation. They are derived
# from measured wedges, including three printed 143 for Zc<100.
jid=pg('../../w03/light/Jilani')[188]
match=re.findall(r'(Mg[\d.]+Pd[\d.]+(?:Ca|Yb)[\d.]+) (<?\d+) (\d+) ',jid)
assert len(match)==24
assert sum(z.startswith('<') for _,z,_ in match)==3
lset={chem(r['formula'])for r in primary if r['paper']=='L17'}
jt=[]
for k,(formula,z,d)in enumerate(match,1):
 raw=Decimal(z.lstrip('<'))
 expect=round(raw/Decimal('0.7'))
 assert expect==int(d) and chem(formula) not in lset
 jt.append(dict(source=src(3),locator=f'p. 163, Table 5.5, #{k}',asset='Jilani_189.jpg',formula=formula,Zc_um=z,reported_Dc_um=d,round_Zc_over_0p7_um=expect,upper_limit=int(z.startswith('<')),L17_duplicate=0,use_as_Dmax=0))
csvout('not_rods.csv',jt)

