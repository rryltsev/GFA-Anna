"""Offline audit. Reads frozen catalog inputs. Writes only beside this script."""
from pathlib import Path
from decimal import Decimal
import json,csv,hashlib,sys,re
D=Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
import pathlib,os
os.chdir(B)
def js(name,obj):(D/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def load(name):return json.loads((D/name).read_text(encoding='utf-8-sig'))
import csv,collections,re,hashlib,json
def read(f,d=','):
 with open(f,encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r,delimiter=d))
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
mask=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask|={r['system']for r in read('round8/light/excluded.csv')}
mask|={r['Система']for r in read('round8/Резерв.csv',';')}
priors=[pathlib.Path('round9/light/reserve.csv'),pathlib.Path('round9/transition/reserve.csv')]+list(pathlib.Path('round9').glob('w0[2345]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}
initial=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
assert len(initial)==762 and len(mask)==791
write('mask.csv',[dict(system=k,historical=k in initial)for k in sorted(mask)])
sources={}
for line in (D/'download.jsonl').read_text(encoding='utf8').splitlines():
 v=json.loads(line)
 if v['status']=='ok':
  f=D/v['name']
  assert sha(f)==v['sha256']
  sources[f.name]=v
write('sources.csv',list(sources.values()))
queries=[]
for p in sorted(D.glob('*.jsonl')):
 if p.stem in ('download','blocks'):continue
 for line in p.read_text(encoding='utf8').splitlines():
  v=json.loads(line)
  queries.append(dict(topic=p.stem,query=v['q'],hits=json.dumps(v['results'],ensure_ascii=False)))
write('queries.csv',queries)

# Table 1, in source order. Raw D values only, including masked and multi-component controls.
tab="""Cu55Zr45 1
(Cu0.5Zr0.5)95Al5 5
(Cu0.5Zr0.5)88Al12 3
(Cu0.5Zr0.5)92Al7Gd1 8
(Cu0.5Zr0.5)91Al7Gd2 8
(Cu0.5Zr0.5)90Al7Gd3 8
(Cu0.5Zr0.5)88Al7Gd5 5
(Cu0.5Zr0.5)86Al7Gd7 5
(Cu0.5Zr0.5)91Al7Y2 5
(Cu0.5Zr0.5)86Al7Y7 5
(Cu0.5Zr0.5)90Ti10 3
(Cu0.5Zr0.5)86Al7Er7 3
(Cu0.5Zr0.5)86Al7Ho7 3
(Cu0.5Zr0.5)86Al7Tb7 3
(Cu0.5Zr0.5)86Al7Dy7 3
(Cu0.5Zr0.5)86Al7Nd7 2
(Cu0.5Zr0.5)86Al7Pr7 2
(Cu0.5Zr0.5)86Al7Ce7 1
(Cu0.5Zr0.5)86Al7La7 1
(Cu0.5Zr0.5)86Al7Ag7 8
(Cu0.5Zr0.5)80Ag20 1
(Cu0.54Zr0.46)92.5Al5Ti2.5 4
(Cu0.55Zr0.45)95Ga5 2
(Cu0.6Zr0.4)95Ta5 1
(Cu0.6Zr0.4)95Nb5 1
(Cu0.42Zr0.58)86Al14 5
(Cu0.4Zr0.6)90Al10 4
(Cu0.53Zr0.47)95Al5 7
(Cu0.47Zr0.53)95Al5 5
(Cu0.6Zr0.4)90Al10 2
(Cu0.53Zr0.47)95Hf5 1
(Cu0.5Zr0.5)94Al5Ni1 2
(Cu0.5Zr0.5)94Al5Co1 2
(Cu0.5Zr0.5)94Al5Fe1 2"""
def tokenize(part):
 pairs=re.findall(r'([A-Z][a-z]?)([\d.]+)',part)
 assert ''.join(k+n for k,n in pairs)==part
 return {k:Decimal(n) for k,n in pairs}
def norm(s):
 if '(' in s:
  inner,w,rest=re.fullmatch(r'\((.+?)\)([\d.]+)(.*)',s).groups()
  d={k:n*Decimal(w)for k,n in tokenize(inner).items()}
  d.update(tokenize(rest))
 else:d=tokenize(s)
 assert sum(d.values())==100 and min(d.values())>0
 return '-'.join(sorted(d)),''.join(k+format(n.normalize(),'f')for k,n in d.items())
rows=[]
for i,line in enumerate(tab.splitlines(),1):
 name,d=line.split()
 sysname,clean=norm(name)
 nelem=len(sysname.split('-'))
 reject='binary'if nelem==2 else '4+'if nelem>3 else '762'if sysname in initial else 'previous reserve'if sysname in mask else 'single claim'
 rows.append(dict(source='CN100445413C',page=6 if i<=12 else 7,table=1,row=i,raw=name,Dmm=d,system=sysname,formula=clean,elements=nelem,screen=reject))
assert len(rows)==34
single=[r for r in rows if r['screen']=='single claim']
assert len(single)==1 and single[0]['row']==24 and single[0]['formula']=='Cu57Zr38Ta5' and single[0]['Dmm']=='1'
write('CN100_table1.csv',rows)
r=single[0]
known=[]
for a in read('data/bulk.csv'):
 try:elems=json.loads(a['composition'])
 except (ValueError,TypeError):continue
 if isinstance(elems,dict) and '-'.join(sorted(elems))==r['system']:known.append(a)
assert not known and r['system'] not in {v['system'] for v in read('round9/catalog/leads.csv')}
u=sources['CN100445413C.pdf']['url']
res=dict(system=r['system'],formula=r['formula'],kind='exact',Dmm=r['Dmm'],url=u+'#page=7',locator='Tang et al., CN100445413C, pp. 5–6 examples 1–34, p. 7 Table 1 no. 24 and note 1. (Cu0.6Zr0.4)95Ta5. Tg 709, Tx 765, Tl 1195 K. Heating rate 20 K/min.',note='Только резерв. Патент на с. 4 допускает ≥70 об.% аморфной фазы по энтальпии. 1 мм — прямое значение D по критерию авторов, полная аморфность №24 не установлена. Для Dmax полностью аморфных стержней точку и границу использовать нельзя. Метод №1 распространён на примеры №2–34, водоохлаждаемая медная форма. Список XRD на с. 5 охватывает №1, 4–7, 11. CN1958831A дублирует тот же опыт.',protocol='CN100445413C_Tang_Ar_arc_copper_mould_suction',asset='CN100445413C_7.jpg',earlier_proxy='')
assert list(res)==list(read('round9/w05/light/reserve.csv')[0])
write('reserve.csv',[res])
print('CN100445413C screen',collections.Counter(r['screen']for r in rows))


def ssRows():
 for f in sorted(D.glob('api*.json')):
  z=json.loads(f.read_text('utf-8'))
  for i,v in enumerate(z['data']):
   t=v['title']
   metals='Ag|Al|Au|Be|Co|Cr|Fe|Ga|Gd|In|Mg|Nb|Nd|Ni|Pd|Si|Sn|Ti|Zn'
   if not re.search(r'glass|amorphous|BMG|disorder',t,re.I):continue
   when='possible Cu-Zr or Cu-Hf'
   if re.search(r'\b(?:'+metals+r')\b',t):when='other elements in title'
   if re.search('film|nanoglass|powder|braz|simulat|molecular dynamic|ab initio|coating|wire|potentia|dynamics|atomistic|thin|electrochemi|diffusion|hydrogen|binary|calculat|model|computation',t,re.I):when='low priority title'
   yield dict(batch=f.stem,id=i,year=v.get('year',''),title=t,doi=v['externalIds'].get('DOI',''),open=(v.get('openAccessPdf')or{}).get('url',''),review=when)
ss=list(ssRows())

write('title_screen.csv',ss)
batches=[]
for f in sorted(D.glob('api*.json')):
 z=load(f.name)
 batches.append(dict(batch=f.stem,source=sources[f.name]['url'],reported=z.get('total'),fetched=len(z['data']),glass_related=sum(v['batch']==f.stem for v in ss),more=bool(z.get('token'))))
write('profile.csv',batches)
print('title search',sum(v['fetched']for v in batches),'glass-related',len(ss),'DOIs',len({v['doi'].lower()for v in ss if v['doi']}))
import re,html,unicodedata
def plain(t):
 return unicodedata.normalize('NFKC',' '.join(html.unescape(re.sub('<.*?>',' ',t,flags=re.S)).split()))
def patparts(f):
 t=f.read_text('utf-8',errors='ignore')
 a=re.search('itemprop="description".*?<section itemprop="claims"',t,re.S)
 tt=plain(a[0]if a else t)
 ftitle=plain(re.search('<title>(.*?)</title>',t,re.S)[1]).split(' - Google Patents')[0]
 return ftitle,tt,t
ps={f.stem:patparts(f) for f in sorted(D.glob('*.html'))if re.match(r'[A-Z]{2,3}\d+[A-Z]\d?$',f.stem)}

def refs(k):
 z=ps[k][2]
 return [(a,plain(b))for a,b in re.findall(r'<tr itemprop="([^"]+?)"[^>]*>(.*?)</tr>',z,re.S)]

def nam(k):return re.findall(r'https://patentimages[^"<> ]*?\.pdf',ps[k][2])[0]
def abstract(k):
 t=ps[k][2];m=re.search(r'itemprop="abstract".*?</div>',t,re.S)
 return plain(m[0])if m else ''

reasons=dict(l.split(' ',1)for l in """CA2657779C Examples include Zn-Al-Mg-Ca coatings on steel. No Cu-Zr-X or Cu-Hf-X rod series established.
CN100445413C Table 1 row 24, D=1 mm for Cu57Zr38Ta5. Reserve only.
CN101538690B Examples 1–6 contain 4+ elements, comparative Cu60Zr30Ti10 is masked.
CN101570837A H1–H8 multicomponent formulations. Table 1 reports mechanical properties.
CN101586221A Cu-Zr-Ti masked.
CN102146550A Zr-Ti-Cu-Al, at least four components.
CN102453845A Examples A1–A5 Cu-Zr-Al-Co-Ag.
CN102534439B Zr-Ti-Al-Fe-Cu mandatory even where Nb, Ag and Pd vanish.
CN103710647B Tested Cu-Zr-Ti and Cu-Zr-Al are masked.
CN103866156A Examples based on Cu-Ti-Zr-Ni.
CN104018101B Examples include Ti, Zr, Ni and Cu or feedstock alloys.
CN104294064A Cu50Zr25Ti15Ni10, four elements.
CN106244946B At least Zr-Cu-Al-Mo.
CN106399871A Multicomponent Zr or Hf containing glasses including Cu, Fe and Al.
CN106756132A Cu54Zr22Ti15Ni6Y3.
CN106756647B At least Zr-Hf-Cu-Fe-Al.
CN109023158B Cu-Al-Ni-Mn-Zr plus Y or Er.
CN109722559B Examples 1–8, four or more elements with oxygen. Cu-Zr-Ti and Cu-Hf-Ti controls masked.
CN111118414B Cu-Ti-Zr target with industrial feedstock. Masked.
CN114657480B At least Zr-Cu-(Ni/Fe/Co)-Al.
CN116254488A Cu-Zr-Al-Ag, Zr-Cu-Al, Cu-Zr-Ti-Ni and treatment with added metallic phases.
CN116580795B Example 1 Cu53.58Zr29.7Hf16.72. Cu-Hf-Zr masked.
CN116695030A Cu-Zr-Al-Y-M composite.
CN118207490B Thermal treatment of CuZrAl. Masked.
CN121852827A Structural components based on multicomponent Zr alloys. No qualifying row series established.
CN1332056C Examples 1–2 melt-spun Cu-Pr-Al ribbons.
CN1351192A Multicomponent Zr-Ti-Cu-Ni alloys with Y additions.
CN1563444A Design method. Zr-Al-Ni and multicomponent Zr-Ti-Cu-Ni-Be controls.
EP0693136B1 Be-containing alloys include Zr-Ti-Cu-Ni-Be. No qualifying series established.
EP1548143B1 Cu-Zr-Al and Cu-Hf-Al systems masked. Supercooled region and mechanical properties.
JP2003239051A Zr-Al-Co and additional Fe, Ni or Cu.
JP6997860B2 Cu-Ti-Zr-Ni plus additional elements.
KR100530040B1 Cu-Ti-Zr-Ni based formulations with additional elements.
RU2596696C1 Zr61.5Cu22Fe5Al10Sm1.5 example, five components.
TWI651416B Zr-Cu-Al-Ni-Ti-M.
US10280494B2 Formula ranges include Hf, Cu, Be. Table 1 gives Zr and Hf contents of commercial alloys, not ternary rod Dmax.
US20040112475A1 Tables 1–3 use Ti. Systems Cu-Zr-Ti and Cu-Hf-Ti masked.
US20050211340A1 Cu-Zr-Al-Ag tested. Cu-Zr-Al control masked.
US7645350B1 Hf-Cu-Ni-Al plus Ti or Nb.
US8163109B1 Hf-Cu-Ni-Al-Sn plus Ti or Nb.
US9353428B2 Zr-Hf-Cu-Al and further additions.
WO2020223162A1 Cu-Zr-Hf-Al and higher-order formulations.""".splitlines())
assert set(ps)==set(reasons),set(ps)^set(reasons)
patents=[]
links=[]
for k in sorted(ps):
 title,t,s=ps[k]
 patents.append(dict(patent=k,url=sources[k+'.html']['url'],title=title,assessment=reasons[k]))
 for a,b in refs(k):
  if a.startswith(('forward','similar','back')):
   m=re.match(r'[A-Z]{2,3}\d+[A-Z]+\d?',b)
   if m:links.append(dict(source=k,related=m.group(),relation=a,downloaded_here=m.group() in ps))
write('patents.csv',patents)
write('patent_links.csv',links)
print('patent links',len(links))

blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf'
 z=pm.open(D/f)
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=sources[f]['url'].split('/')[-1],url=sources[f]['url'],sha256=sha(D/f),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()

add('CN100445413C',[(3,3,'text','Background and objective. No measured diameter data.'),(4,4,'text','Threshold ≥70 vol.% amorphous phase assessed via enthalpy. The specification allows Ta as M with Al = 0. Metal mould suction casting.'),(5,5,'figure_index','Figures 1, 3, 5 cover examples 1, 4–7 and 11 by XRD. No individual diffraction trace listed for no. 24.'),(6,6,'table','Example 1 uses a Ti-gettered Ar arc furnace, remelting, suction into a water-cooled copper mould. Examples 2–34 refer to this method. Table 1 rows 1–12.'),(7,7,'table','Table 1 rows 13–34 and note 1. D is critical diameter in mm under these experimental conditions. No. 24, (Cu0.6Zr0.4)95Ta5, D = 1 mm, Tg = 709 K, Tx = 765 K, Tl = 1195 K. No. 25 is Nb.'),(8,8,'figure','Figure 1 is XRD of Cu55Zr45 only, not the Ta-bearing alloy.')])
add('CN1958831A',[(7,7,'table','Original application. Same Table 1 no. 24, same note, same application number 200510117160.5. No additional experiment.')])
add('Othesis',[(61,47,'table','Table 3.4. Cu50Zr50 specimens with 324, 2090, 2020, 4390, 4330 ppm oxygen. Repeats at nominal 0, 2000 and 5000 ppm. DSC data only.'),(63,49,'figure','Fig. 3.5. As-spun ribbons, not cylindrical specimens.')])
add('Yang',[(3,'241913-2','figure','Fig. 1 compares the as-spun binary Cu-Zr ribbons with 3 mm BMG rods containing Nb or Sn.'),(4,'241913-3','text','Minor additions of Nb (1.5 and 2.5 at.%) and Sn (2 at.%) to Cu61.8Zr38.2. Both systems historically masked.')])
add('HfBe',[(3,188,'figure','Fig. 2, Cu48Hf40Al8Be4. XRD and HRTEM confirm glass at 8 mm, crystalline contributions at 10 mm. Four elements.')])
add('Hf50Cu30',[(2,2358,'figure','Fig. 3 and text. Hf50Cu30Ni10Al10 rods amorphous at 2–3 mm, crystalline at 4 mm. Four elements.')])
add('HfTaCN',[(2,350,'figure','Sections 1 and 2.1, Fig. 1. Cu-Zr-Al-Ta composites, further additions of Ti, Co and Sn. Diameter 2 mm. All patterns have crystalline peaks.')])
add('TaEffectCN',[(2,268,'figure','Sections 1 and 2.1, Fig. 1. Ta = 2, 5 and 7 at.% added to Cu-Zr-Al-Sn, 2 mm sample rods. Five elements.')])
add('CN109722559B',[(6,6,'text','Paragraphs 0047–0061, examples 1–3. O additions to Cu-Zr-Ti-Fe/Co, Cu-Zr-Ti-Ni and Cu-Zr-Ti.'),(7,7,'text','Examples 4–8. Example 4 uses oxygen 0.1, 0.2 and 0.3 at.% at constant Ti15 Cu-Hf base, 5 mm rods. Control Cu-Hf-Ti crystalline, historically masked. Example 5 contains Cu,Zr,Hf,O.')])
add('XuPrelim',[(12,'xii','text','List of tables, chapter 3. Tables 3.1 and 3.2 characterize three best glass formers in Cu-Zr and Cu-Hf. Index only, not source data.')])
add('Ta2224',[(1,2224,'text','Section 2, Cu60Zr30Ti10 plus Ta forms four-component composite specimens in a 1 mm cylindrical mould. Ternary control includes Ti and is excluded.')])
add('Ir',[(1,1485,'text','Section 2, melt-spun Zr70Cu20Ir10 ribbon, 0.03 by 1 mm.'),(2,1486,'figure','Fig. 3, XRD of the Ir-bearing ribbon as-spun and annealed at 719 K.')])
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'patents',len(patents),'PDF pages',len(blocks),'reserve',1)



