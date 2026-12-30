"""Offline verification for w13. All writes are in the directory of this file."""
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
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv') for i in range(2,13)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,78),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))+sorted(Path('round9/w10').glob('*/reserve.csv'))+sorted(Path('round9/w11').glob('*/reserve.csv'))+sorted(Path('round9/w12').glob('*/reserve.csv'))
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

allprior=['round9/w12/alloys/network.csv','round6/light/openalex.csv','round8/light/index.csv','round8/mining/catalog.csv','round9/w06/minor/index.csv','round9/w08/union.csv','round9/w09/union.csv','round9/w09/rare/network.csv','round9/w10/supp/literature.csv','round9/w03/lit/citations.csv','round9/w07/light/citing.csv','round9/w11/lanthanides/network.csv','round9/w11/abstracts.csv']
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
 for a in z.get('reference')or[]: addrecord(a.get('DOI'),a.get('article-title'),p.stem+':refs')
def isold(r):return bool(r['prior']or(r['doi'] and r['doi']in old_doi)or norm(r['title'])in old_title)
select=[r for r in catalog.values()if r['source']]
new=[r for r in select if not isold(r)]


for r in load('leg5.json'):
 if r['name']in ('CuCity.pdf','Citypred.pdf'):
  assert (D/r['name']).read_bytes().startswith(b'%PDF')
  links[r['name']]=r['url']


seedrows=[]
for i,doi in enumerate(load('seeds.json')):
 z=load(f's2_{i}.json')if (D/f's2_{i}.json').is_file()else{}
 x=load(f'cr_{i}.json')['message'] if(D/f'cr_{i}.json').is_file()else{}
 if z.get('externalIds',{}).get('DOI'):assert doi.lower()==z['externalIds']['DOI'].lower(),(i,doi)
 if x and doi.lower()!=x['DOI'].lower():
  assert norm(x["title"][0])==norm(z["title"])
 seedrows.append(dict(id=i,url='https://doi.org/'+doi,crossref_doi=x.get('DOI',''),title=z.get('title')or x.get('title',[''])[0],year=z.get('year')or x.get('published',{}).get('date-parts',[['']])[0][0],s2=int(bool(z)),crossref=int(bool(x)),n_cited_by_found=len(z.get('citations')or[]),n_refs_found=len(z.get('references')or[]),oa_url=(z.get('openAccessPdf')or{}).get('url','')))
csvout('seeds.csv',seedrows)
def netrow(i,r):
 t=r['title']
 return dict(id=i,doi=r['doi'],title=' '.join(t.split()),link=r['pdf'],source='|'.join(r['source']),prior_title_or_doi=int(isold(r)),initial_index='|'.join(r['prior']),Ni_Mg_Cu_search=int(bool(metal(t)and(set(syms(t))&{"Ni","Mg","Cu","Nb","Ta","Zr","Se","Sb","Ca"}or re.search("nickel|magnesium|copper|zirconium|niobium|tantalum|antimony",t,re.I)))),elements_in_title='-'.join(syms(t)),guess_only=pstatus(t))
net=[netrow(i,r)for i,r in enumerate(select)]
csvout('network.csv',net)
qs=[dict(block=i,query=s,returned_headings=len(a['hits'])) for i,a in enumerate(load('search.json')) for s in a['q']]
csvout('queries.csv',qs)
def src(i):return seedrows[i]['url']


assert len(daykey|nightkey)==107
def gaprows(rows,campaign):
 groups=collections.defaultdict(list)
 for r in rows:
  groups[r['Система'],r.get('Серия')or r['Ссылка']].append(r)
 answer=[]
 for (s,series),rr in sorted(groups.items()):
  n=len(rr)
  assert len({chem(r['Состав, ат.%'])for r in rr})==n and all(system(r['Состав, ат.%'])==s for r in rr)
  exact=[Decimal(r['Численный Dmax, мм'].replace(',','.'))for r in rr if r['Численный Dmax, мм']]
  bounds=sum(bool(r['Граница, мм'])for r in rr)
  samples=sum(bool(r['Только размер образца, мм'])for r in rr)
  assert all(sum(bool(r[k])for k in ['Численный Dmax, мм','Граница, мм','Только размер образца, мм'])==1 for r in rr)
  neq=sum(x!=y for x,y in itertools.combinations(exact,2))
  answer.append(dict(campaign=campaign,system=s,series=series,n=n,exact=len(exact),bounds=bounds,samples=samples,neq_pairs=neq,missing_at_least=max(0,5-len(exact)),masked=int(s in more),url='|'.join(sorted({r['Ссылка']for r in rr}))))
 return answer
overnight=gaprows(night,'w01-12')
legacy=gaprows(day,'round8 by reference')
ranking=sorted(overnight+legacy,key=lambda r:(r['masked'],-r['exact'],-r['n'],-r['bounds'],r['system'],r['series']))
prev=read('round9/w12/Отбор_01–12.csv',';')
reference={(r['Система'],r['Серия']):tuple(int(r[k])for k in ('Составов','Чисел','Границ','Только размер','Строгих пар по числам'))for r in prev}
repeat={(r['system'],r['series']):tuple(r[k]for k in ('n','exact','bounds','samples','neq_pairs'))for r in overnight}
assert reference==repeat
assert max(r['exact']for r in overnight)==1
assert max(r['exact']for r in ranking if not r['masked'])==3
csvout('gaps.csv',ranking)
sources07=read('round6/transition/thresholds.tsv','\t')
idx07=[q for q in sources07 if q['source']=='Zhang10Sb']
assert len(idx07)==7
def audit(f,url,loc,decision,d='',kind=''):
 assert total(f)==100,f
 r=overlap(f)
 r.update(url=url,locator=loc,n_components=len(chem(f)),Dmm=d,kind=kind,interpretation=decision)
 return r
rows=[]
for r in idx07:
 x=Decimal(r['location'].split('Sb')[1]);ts=dict(chem(r['formula']))
 assert abs(ts['Ni']-(100-x)*8/13)<Decimal('5e-9') and abs(ts['Nb']-(100-x)*5/13)<Decimal('5e-9')
 assert r['Dmm']==('>=3' if x<=1 else '<3')
 rows.append(audit(r['formula'],'https://ars.els-cdn.com/content/image/1-s2.0-S0925838809022592-gr1.jpg',r['location'],'previously read in round6, bound only, monotonicity needed for <3',r['Dmm'],'bound'))
for start in [Decimal('59.5'),Decimal('62')]:
 f=f'Ni{start*Decimal(".99")}Nb{(100-start)*Decimal(".99")}Sb1'
 rows.append(audit(f,rows[0]['url'],f'Fig. 1, top line marked Ni{start}, Sb1','comparison outside main x sweep, sharp features. No new maximum or confirmed separate diameter'))
rows.append(audit(idx07[0]['formula'],'https://doi.org/10.1088/1742-6596/144/1/012052','Lu 2009, PDF p. 3, Fig. 1','same nominal as Zhang 2010. Possible reuse of the XRD pattern',3,'sample'))
for i in [12,13]:
 rows.append(audit(idx07[1]['formula'],'https://doi.org/'+load('seeds.json')[i],'title or abstract, Sb0.5','same nominal as Zhang 2010, single composition'))
for f in ['Zr46Cu46Al8','Zr42Cu42Al8Ag8','Zr56Co28Al16','Zr53.2Co26.6Al15.2Ag5']:
 rows.append(audit(f,links['CuCity.pdf'],'PDF p. 72, Ch.3, 3.1','diameter of specimens only',3,'sample'))
for x in [0,5,10,15,20,25]:
 f='Ni60Ta15'+(f'Ti{25-x}'if x<25 else '')+(f'Zr{x}'if x else '')
 rows.append(audit(f,'https://doi.org/10.2320/matertrans.47.2358',f'Fig. 3, p. 2360, x={x}','DSC of melt-spun material'))
for f,d in [('Ni60Ta15Ti20Zr5',1),('Ni48Ta15Ti20Zr5Co7Cu5',1.5)]:
 rows.append(audit(f,'https://ars.els-cdn.com/content/image/1-s2.0-S0921509307018102-gr4.jpg','Fig. 4','more than three elements',d,'sample'))

for f in ['Ni60Ta15Ti20Zr5','Ni60Ta20Ti15Zr5']:
 rows.append(audit(f,src(35),'p. 2360, Fig. 5, Discussion','four elements, crystallinity at 1.5 mm',1,'sample'))
for f in ['Zr70Cu29Pd1','Zr70Cu29Pt1','Zr70Cu29Au1']:
 rows.append(audit(f,src(39),'p. 1944, Figs. 15–16','melt-spun ribbon, XRD after annealing'))
rows.append(audit('Zr70Cu29Pt1',src(38),'p. 723, §2','computer simulation'))
rows.append(audit('Zr70Cu20Ir10',src(43),'p. 1485, §2','melt-spun ribbon of 0.03 x 1 mm^2'))
rows.append(audit('Zr70Cu20Rh10',src(44),'abstract','single roller melt spinning'))
for M in ('Fe','Co','Cu'):rows.append(audit(f'Zr70{M}10Pd20',src(41),'abstract','melt-spun'))
for x in (10,15,20,25,30):
 rows.append(audit(f'Ni60Ta{40-x}Ti{x}',src(35),f'p. 2359, Fig. 1, §3, x(Ti)={x}','Five ternaries in DSC of ribbons. General bound for system below 1 mm is not assigned to individual casts.'))
assert 'TiAl' in load('cr_17.json')['message']['title'][0]
ta=load('TaCorrection.json')['message']
assert 'Ta substitution' in ta['title'][0] and ta['DOI']=='10.1016/j.jnoncrysol.2017.07.004'
for x in (5,10,15,20,25,30,35):
 rows.append(audit(f'Ni62Nb{38-x}Ta{x}','https://doi.org/'+ta['DOI'],f'Fig. 1a, x(Ta)={x}','masked762. Fixed diameter of as-cast specimens. See ODS TiAl DOI correction in notes.',2,'sample'))
assert all(r['masked762']for r in rows[-7:])
assert not any(r['n_components']==3 and not r['masked762']and not r['strict9']and r['kind']in ('sample','bound','exact')for r in rows[12:])
csvout('audit.csv',rows)
authors=['2108011257','14639936','12458562']
members=[{e['paperId']:e for e in load(f'au_{p}.json')['data']}for p in authors]
together=[]
ids=set.intersection(*map(set,members))
for key in sorted(ids):
 rec=members[0][key];url=(rec.get('externalIds')or{}).get('DOI')or''
 together.append(dict(id=key,title=rec['title'],year=rec.get('year'),doi=url,source='https://www.semanticscholar.org/paper/'+key,author_ids='|'.join(authors),NiNbSb=int(bool(re.search('Sb',rec['title'])))))
assert len(ids)==7 and sum(r['NiNbSb']for r in together)==4
assert {load(f's2_{i}.json')['paperId']for i in (0,11,12,13)}=={q['id']for q in together if q['NiNbSb']}
csvout('authors07.csv',together)
x,y=[load(f'cr_{i}.json')['message']for i in [23,24]]
assert x['page']==y['page']=='13-14'and norm(x['title'][0])==norm(y['title'][0])
assert [a['family']for a in x['author']]==[a['family']for a in y['author']]
assert sha('round9/w06/ni/MT4403.pdf')==sha(D/'Arai03.pdf')


from PIL import Image
import numpy as np
def ink(p):return (255.-np.array(Image.open(p).convert('L')))/255.
def zprofile(p,x0,x1,lo,hi):
 a=ink(p)
 x=np.arange(math.ceil(x0+2),int(x1-2))
 y=np.arange(a.shape[0])[:,None]
 s=20+(x-x0)*50/(x1-x0)
 yhi=np.broadcast_to(hi(s),s.shape)[None,:];ylo=np.broadcast_to(lo(s),s.shape)[None,:]
 w=(np.maximum(a[:,x]-.08,0))*(y>=ylo)*(y<=yhi)
 ok=w.sum(0)>0
 ybar=(w[:,ok]*y).sum(0)/w[:,ok].sum(0)
 return s[ok],-ybar
qLu,dLu=zprofile('round9/w03/transition/Lu2009_3.png',119.5,364.0,lambda x:570,lambda x:666)
def expct(x):return 281.6-.14*(x-20)-9*np.exp(-.5*((x-42)/3.5)**2)
qZ,dZ=zprofile('round6/transition/NiSb_1.jpg',20.5,358.0,lambda x:expct(x)-4.6,lambda x:expct(x)+4.6)
q=np.arange(22,68,.25)
u,v=np.interp(q,qLu,dLu),np.interp(q,qZ,dZ)
def cor(x,y):return round(float(np.corrcoef(x,y)[0,1]),4)
def trendless(x,radius):
 k=2*radius+1
 return x-np.convolve(np.pad(x,radius,mode='reflect'),np.ones(k)/k,mode='valid')
xrd=dict(Lu_n=len(qLu),Zhang_n=len(qZ),raw=cor(u,v),residual={str(t):cor(trendless(u,t),trendless(v,t))for t in [3,5,10,15]})
def grid(p,mid):
 im=Image.open(p).convert('L').crop(mid).resize((96,96),Image.Resampling.BOX)
 return (255-np.array(im)[15:88,9:87]).astype(float)
u1=grid(D/'Arai06_3.jpg',(92,95,355,395))
v1=grid(D/'Arai08_gr1.gif',(20,0,352,434))
def scoreGrid(a,b):return dict(correlation=cor(a.ravel(),b.ravel()),control_mirror_x=cor(a.ravel(),b[:,::-1].ravel()),control_mirror_y=cor(a.ravel(),b[::-1].ravel()),profile_x=cor(a.sum(0),b.sum(0)),profile_y=cor(a.sum(1),b.sum(1)))
profiles=dict(xrd=xrd,DSC=scoreGrid(u1,v1))


def other(s):return 265-.29*(s-20)-20*np.exp(-.5*((s-42)/3.2)**2)
qB,dB=zprofile('round6/transition/NiSb_1.jpg',20.5,358.0,lambda x:other(x)-7,lambda x:other(x)+7)
qC,dC=zprofile('round6/transition/NiSb_1.jpg',20.5,358.0,lambda x:other(x)-33.5,lambda x:other(x)-19.5)
b=np.interp(q,qB,dB);c=np.interp(q,qC,dC)
metrics=[]
for tag,curve in [('Sb0.2',v),('Sb0.5',b),('Sb1',c)]:
 for radius in [0,3,5,10,15]:
  a,d=(trendless(u,radius),trendless(curve,radius))if radius else(u,curve)
  core=(q>23)&(q<62)
  metrics.append(dict(Zhang_trace=tag,half_width=radius*0.25,R=cor(a,d),R_unlettered=cor(a[core],d[core]),control_shift_negative_0p75=cor(a[3:],d[:-3]),control_shift_positive_0p75=cor(a[:-3],d[3:])))


loc='round9/w13/series/'
evidence=[
 (loc+'CuCity.pdf',links['CuCity.pdf'],[(6,'p. iv, Acknowledgements','Научный руководитель C. H. Shek. В одной группе работали J. L. Zhang и J. X. Lu. Zhang помогал в подготовке образцов.'),(72,'p. 55, Ch. 3 §3.1, Fig. 3.1','Четыре сплава на основе Zr. Дуговая плавка в аргоне с Ti, всасывание в водоохлаждаемую медную форму, Ø3 мм и длина порядка 60 мм. Диаметр задан для образцов. Перенос на Ni–Nb–Sb недопустим.')]),
 (loc+'Citypred.pdf',links['Citypred.pdf'],[(4,'abstract','Прогнозирование образования стёкол в Zr–Cu–Al и двух бинарных системах.')]),
 (loc+'ESG24.pdf',links['ESG24.pdf'],[(71,'Michalik et al., text and ref. 2','Публикация об Mg–Ni–Ca процитирована. Данные авторов по лентам других составов не дополняют искомую серию.')]),
 ('round9/w06/ni/MT4706.pdf',src(35),[(2,'p. 2359, §3','Общая граница менее 1 мм для тройных Ni–Ta–Ti. Нельзя присоединять её к каждой отдельной строке DSC.'),(3,'p. 2360, Figs. 3–6','Рис. 3 содержит измерения на быстрозакалённом материале. Оба стержня на рис. 5 четырёхкомпонентные. В обозначениях на рис. 6 есть Nb при Ti в подписи.')]),
 ('round9/w03/transition/Lu2009.pdf','https://iopscience.iop.org/article/10.1088/1742-6596/144/1/012052/pdf',[(3,'p. 2, §3, Figs. 1–2','XRD для состава Sb0.2 при Ø3 мм. В §3 нагрев 20 К/мин, Tg 869 К, Tx 925 К. На рис. 2 Zhang 2010 сверху скорость 40 К/мин.')]),
 (loc+'ZrPt.pdf',links['ZrPt.pdf'],[(1,'p. 723, §2','Численная модель Zr70Cu29Pt1. Ссылка 6 ведёт к эксперименту на лентах.')]),
 (loc+'Saida02.pdf',links['Saida02.pdf'],[(8,'p. 1944, §4.4, Figs. 15–16','Zr70Cu29M1 при M = Pd, Au, Pt. Все три образца приготовлены как ленты. Дифрактограммы измерены после отжига.')]),
 (loc+'Li01.pdf',links['Li01.pdf'],[(1,'p. 1485, §2','Состав Zr70Cu20Ir10. Ленты с сечением 0,03 × 1 мм. Указанные в первом абзаце 30 мм относятся к более сложным составам.')])]
blocks=[]
for path,url,pgs in evidence:
 with pm.open(path)as doc:
  for page,label,note in pgs:
   p=doc[page-1]
   render=f'{Path(path).stem}_{page}.jpg'
   if path.endswith('MT4706.pdf'):render=f'Arai06_{page}.jpg'
   if path.endswith('Lu2009.pdf'):render='../../w03/transition/Lu2009_3.png'
   assert (D/render).is_file()
   blocks.append(dict(source=path,url=url+'#page='+str(page),page=page,locator=label,render=render,doc_sha256=sha(path),image_sha256=sha(D/render),method='manual visual check',note=note))
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
jsout('extraction.json',dict(purpose='Selected visual evidence only, not full-document transcription',documents=len(evidence),reviewed_pages=len(blocks),tool='PyMuPDF',local=True,external_ocr=False,proof='blocks.jsonl'))
(D/'document.md').write_text('# Локаторы и визуальная проверка страниц\n\nПриведены краткие наблюдения при просмотре отобранных страниц.\n\n'+'\n\n'.join(f"### [{Path(b['source']).stem}, p. {b['page']}]({b['url']}) · [{b['locator']}]({b['render']})\n\n{b['note']}"for b in blocks)+'\n',encoding='utf8')


checks=[]
def st(t,url,l,mode,note):
 checks.append(dict(target=t,url=src(url)if isinstance(url,int)else url,locator=l,access=mode,decision=note))
st('07 Nb-Ni-Sb',0,'pp. 513–516, Experimental, Results opening, Figs. 1–2','open sections, figures only','8 Sb loadings including 0. Only one imposed diameter for seven ternaries, no per-composition critical diameter in the visible text.')
st('07 Nb-Ni-Sb','https://www.sciencedirect.com/science/article/abs/pii/S0925838809022592','Results, XRD on rod cross-sections','indexed text','Copper mould suction, 3 mm. The opening list does not assign the two additional comparison ratios in Fig. 1.')
st('07 Nb-Ni-Sb',11,'p. 2, §3, Figs. 1–2','PDF w03, new independent comparison','One Sb0.2 nominal at 3 mm, probable pattern reuse. No additional maximum.')
st('07 Nb-Ni-Sb',12,'title and abstract','bibliographic','Corrosion, Sb0.5. No new five-specimen sweep.')
st('07 Nb-Ni-Sb',13,'INEC 2010, abstract','bibliographic','Sb0.5 crystallization only in visible record. Conference program endpoint returns HTML.')
st('07 Nb-Ni-Sb','https://www.mdpi.com/1996-1944/3/12/5320','ref. 46','publisher HTML search','Reference to Zhang, not an independent experimental series.')
st('07 Nb-Ni-Sb',load('c2.json')[0]['url'],'Junxia Lu, thesis, 2010','index only, HTTP 403 locally','Indexed abstract mentions Sb0.5. No full text for an upper bound.')
st('07 Nb-Ni-Sb',links['thesis_openaire.json'],'returned title','JSON','False match Ni-Zr-Nb-Al, excluded.')
st('07 group',links['CuCity.pdf'],'PDF pp. 6 and 72','PDF','Same group and apparatus context. Four Zr-based compositions with standard 3 mm rod diameter.')
st('07 group',links['Citypred.pdf'],'PDF pp. 3–4','abstract PDF','Zr-Cu-Al and binaries, no Ni-Nb-Sb.')
st('Ag-Nb-Ni',1,'Chinese paper, §3 and figures','prior full text w08','Yuan with Y.M. Wang, basis 62.5 at.% Ni differs from Ni8Nb5. Existing 1 exact and 3 bounds.')
st('Ag-Nb-Ni','https://www.xueweilunwen.com/doc/1482634','Yuan Liang dissertation','index only','No accessible new diameter table.')
st('Ni-Ta-Ti',35,'pp. 2359–2360, §3, Figs. 3–6','PDF w06, new comparison','System-level dc below 1 mm. Fig. 3 is DSC on melt-spun material. Fig. 5 concerns quaternaries.')
st('Ni-Ta-Ti',33,'Fig. 1, Fig. 3, Fig. 4 and public abstract/sections','open figures only and indexed text','Conditional reading. No symbol-to-composition assignment for Fig. 3 from image alone, Fig. 4 labels 4 and 6 elements.')
st('Ni-Ta-Ti',34,'same hash as w06/ni/MT4403.pdf','PDF','Already read. Filename Arai03 is a working ID only. First author is Tao Zhang.')
st('Nb-Ni-V',links['NiNbV2.html'],'A.V. Vagin, thesis summary, 1998, description of chapter 2','public transcription','18 cm is the Cu wheel diameter. Ribbons and flakes only.')
st('09 Ca-Mg-Ni',2,'references, citations and coauthor search','bibliographic','No new table in linked works. Diverse secondary size annotations not assumed to be critical rod diameters.')
for j in [23,24]:
 st('09 Ca-Mg-Ni',j,'TMS 2016, pp. 13–14','bibliographic','Same authors, title, and pages. A single contribution for follow-up.')
st('09 Ca-Mg-Ni',links['ESG24.pdf'],'NCM15 / ESG15, PDF p. 71, ref. 2','PDF','Laws cited only. Different magnesium alloy families, ribbons.')
st('09 Ca-Mg-Ni',links['UNSW.html'],'annual reports','university website','No additional ternary diameter data retrieved.')
st('Cu-Se-Zr',3,'references and citations','bibliographic','Two outgoing leads from cited-by. Gold melt or Nb microalloying. No new independent Se casting series.')
st('Cu-Zn-Zr',10,'author profiles and citations','bibliographic','No new verified diameter limits. Related Zn rods already in round 8.')
st('Cu-Zn-Zr',15,'pp. 2136–2139','round8 control','Six sample diameters cannot fill the row of maxima.')
st('Indian theses',links['IISC.html'],'materials alumni, Biswas and Basu','institutional HTML','Targeted author and thesis search.')
st('Indian theses',links['BHU.html'],'theses supervised, Singh and Kumar','institutional HTML','Zr50Cu40Al10, excluded ternary, indentation.')
st('Indian theses',links['Shodh.html'],'public catalogue search','challenge page','No thesis data used.')
st('Mg-Cu-RE',links['BiswasG.html'],'Biswas, Tripti, entries 33–34','indexed abstract','The same handle 2005/750 twice. Tg/Tl, Delta Tx, gamma, not a verified casting table.')
st('Mg-Cu-RE','https://etd.iisc.ac.in/handle/2005/750','IISc handle 2005/750','HTTP 502, no full text','Thesis cannot be used as positive or negative evidence on missing measurements.')
st('Mg-Cu-RE',36,'ch. 12, pp. 413–449','Crossref metadata, publisher page 403','Review and design context only. No candidate diameter series confirmed.')
st('Mg-Cu-Y',load('c2.json')[1]['url'],'IJEMS 21 (2014) 259–264, PDF p. 5','indexed text only, HTTP 502 locally','One chemistry Mg65Cu25Y10, masked. No transfer from attempts at other diameters.')
st('Co-Fe-Ta-B-Cr-Si',load('c2.json')[2]['url'],'IJEMS 21 (2014) 111–115','indexed text only, HTTP 502 locally','More than three elements.')
st('Cu-Pt-Zr',38,'p. 723, §2','PDF','Numerical model. Ref. 6 checked separately.')
st('Cu-Pt-Zr',39,'p. 1944, §4.4, Figs. 15–16','PDF','Ribbons for Pt, Pd and Au. Followed refs. 40–43.')
st('Zr-TM-Pd',41,'abstract','publisher text','TM Fe, Co or Cu. Melt-spun.')
st('Cu-Pd-Zr',42,'title','bibliographic','Masked system.')
st('Cu-Ir-Zr',43,'p. 1485, §2','scanned PDF, visual reading','Ribbons. Diameter at introduction refers to other chemistry.')
st('Cu-Rh-Zr',44,'abstract','publisher text','Single-roller melt spinning.')
st('Cu-Pt-Zr',45,'abstract','abstract','No explicit set of five critical diameters in the abstract.')
st('Nb-Ni-Ta',links['TaControl.jpg'],'Fig. 1a, pp. 452–455','publisher figure and text','Seven rods fixed diameter 2 mm. Correct DOI 10.1016/j.jnoncrysol.2017.07.004. Masked.')
csvout('status.csv',checks)
repeated=[]
for i,tag,comment in [
 (9,'Lu 2009, Fig. 1','Rod D=3 mm, lower bound. XRD fine features agree with Zhang 2010. Lu Fig. 2 DSC 20 K/min differs from 40 K/min in Zhang.'),
 (10,'Lu 2013','Passivation, same nominal, no transfer of rod sizes.'),
 (11,'Lu 2010','Crystallization, same nominal, no transfer of rod sizes.'),
 (24,'Arai 2006 Fig. 5','Quaternary specimen at 1 mm and crystalline phase at 1.5 mm. Same composition also in later diagram.'),
 (29,'Kudo 2024','The same composition as Saida Fig. 15. Simulation, not a melt.')]:
 r=rows[i]
 assert sum(chem(q['formula'])==chem(r['formula'])for q in rows)>1
 repeated.append(dict(system=r['system'],formula=r['formula'],source=r['url'],loc=r['locator'],series=tag,comment=comment))
csvout('repeated.csv',repeated)


csvout('xrd.csv',[dict(angle=ang,Lu_Sb02_y_px=round(-p,5),Zhang_Sb02_y_px=round(-w,5),Zhang_Sb05_y_px=round(-s,5),Zhang_Sb1_y_px=round(-t,5)) for ang,p,w,s,t in zip(q,u,v,b,c)])
csvout('xrd_comparison.csv',metrics)
jsout('similarity.json',profiles)
assert metrics[1]['R']>.8 and abs(metrics[6]['R'])<.2 and abs(metrics[11]['R'])<.2
assert profiles['DSC']['correlation']>.8
assert all((D/f).exists()for f in links)
csvout('sources.csv',[dict(asset=f,url=links[f],size=(D/f).stat().st_size,sha256=sha(D/f))for f in sorted(links)])
previous_files=nightfiles+priorfiles+list(map(Path,allprior))+list(map(Path,[
 'round8/mining/excluded.txt','round8/observations.csv','round8/light/excluded.csv','round8/Резерв.csv','round9/w12/Отбор_01–12.csv','round9/w12/alloys/reserve.csv','round9/catalog/leads.csv','data/bulk.csv',
 'round6/transition/thresholds.tsv','round6/transition/NiSb_1.jpg','round6/transition/NiSb_2.jpg','round9/w03/transition/Lu2009.pdf','round9/w03/transition/Lu2009_3.png','round9/w06/ni/MT4706.pdf','round9/w06/ni/MT4403.pdf']))
csvout('prior_inputs.csv',[dict(path=f.as_posix(),size=f.stat().st_size,sha256=sha(f))for f in sorted(set(previous_files))])
with open('round9/w12/alloys/reserve.csv','r',encoding='utf-8-sig')as f:cols=next(csv.reader(f))
with (D/'reserve.csv').open('w',encoding='utf-8-sig',newline='')as f:csv.writer(f,lineterminator='\n').writerow(cols)
summary=dict(seeds=len(seedrows),crossref=sum(q['crossref']for q in seedrows),semantic=sum(q['s2']for q in seedrows),author_files=len(list(D.glob('au_*.json'))),bulk_hits={p.stem:len(load(p.name)['data'])for p in sorted(D.glob('bulk_*.json'))},web_groups=len(load('search.json')),queries=len(qs),network=len(net),new_title_or_doi_keys=len(new),prior_indexes=len(allprior),excluded=len(blocked),accepted_systems=len(strict9),control='Ag-P-Pt',day=len(day),night=len(night),distinct_old_nominals=len(daykey|nightkey),raw_rows=len(raw),night_series=len(overnight),night_exact=sum(r['exact']for r in overnight),night_bounds=sum(r['bounds']for r in overnight),night_samples=sum(r['samples']for r in overnight),day_groups_by_link=len(legacy),night_unequal_pairs=sum(r['neq_pairs']for r in overnight),candidate_records=len(rows),prefilter=sum(r['Ni_Mg_Cu_search']for r in net),prefilter_new=sum(r['Ni_Mg_Cu_search']for r in net if not r['prior_title_or_doi']),prefilter_possible_ternary_new=sum(r['Ni_Mg_Cu_search']for r in net if not r['prior_title_or_doi']and r['guess_only']=='free'),n_pages=len(blocks),n_sources=len(links),new_strict=0,reserve=0)
jsout('summary.json',summary)
print(json.dumps(summary,ensure_ascii=False))

