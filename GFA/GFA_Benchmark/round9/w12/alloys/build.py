"""Offline verification for w12. All writes are in the directory of this file."""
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
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv') for i in range(2,12)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,76),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))+sorted(Path('round9/w10').glob('*/reserve.csv'))+sorted(Path('round9/w11').glob('*/reserve.csv'))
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
allprior=['round6/light/openalex.csv','round8/light/index.csv','round8/mining/catalog.csv','round9/w06/minor/index.csv','round9/w08/union.csv','round9/w09/union.csv','round9/w09/rare/network.csv','round9/w10/supp/literature.csv','round9/w03/lit/citations.csv','round9/w07/light/citing.csv','round9/w11/lanthanides/network.csv','round9/w11/abstracts.csv']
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

seedrows=[]
for i,doi in enumerate(load('seeds.json')):
 z=load(f's2_{i}.json')if (D/f's2_{i}.json').is_file()else{}
 x=load(f'cr_{i}.json')['message'] if(D/f'cr_{i}.json').is_file()else{}
 if z.get('externalIds',{}).get('DOI'):assert doi.lower()==z['externalIds']['DOI'].lower(),(i,doi)
 if x and doi.lower()!=x['DOI'].lower():
  assert i==43 and x['DOI']=='10.56646/jjapcp.7.0_011103' and x['title'][0]==z['title']
 seedrows.append(dict(id=i,url='https://doi.org/'+doi,crossref_doi=x.get('DOI',''),title=z.get('title')or x.get('title',[''])[0],year=z.get('year')or x.get('published',{}).get('date-parts',[['']])[0][0],s2=int(bool(z)),crossref=int(bool(x)),n_cited_by_found=len(z.get('citations')or[]),n_refs_found=len(z.get('references')or[]),oa_url=(z.get('openAccessPdf')or{}).get('url','')))
csvout('seeds.csv',seedrows)
def netrow(i,r):
 t=r['title']
 return dict(id=i,doi=r['doi'],title=' '.join(t.split()),link=r['pdf'],source='|'.join(r['source']),prior_title_or_doi=int(isold(r)),initial_index='|'.join(r['prior']),light_search=int(bool(maybe(t))),elements_in_title='-'.join(syms(t)),guess_only=pstatus(t))
net=[netrow(i,r)for i,r in enumerate(select)]
csvout('network.csv',net)
qs=[dict(block=i,query=s,returned_headings=len(a['hits'])) for i,a in enumerate(load('search.json')) for s in a['q']]
csvout('queries.csv',qs)
def src(i):return seedrows[i]['url']
# Visual readings. Do not use rows as targets.
def audit(f,origin,unit,loc,decision,d='',kind=''):
 assert total(f)==100,f
 out=overlap(f)
 prev=[r for r in strict if chem(r['formula'])==chem(f)]
 if prev:out['old_D_mm']=prev[0]['Dmm']
 else:out['old_D_mm']=''
 out.update(source=origin,locator=loc,unit=unit,n_elements=len(chem(f)),diameter_mm=d,kind=kind,reason=decision)
 return out
T1=[
 ('Ce70Al10Cu20',2),('Ce70Al15Cu15',2),('Ce65Al15Cu20',2),('Ce60Al20Cu20',3),('Ce55Al25Cu20',1),
 ('Ce69.8Al10Cu20Co0.2',8),('Ce69.5Al10Cu20Co0.5',10),('Ce69Al10Cu20Co1',10),('Ce68Al10Cu20Co2',10),('Ce65Al10Cu20Co5',8),
 ('Ce61.2La6.8Al10Cu20Co2',''),('Ce47.6La20.4Al10Cu20Co2',''),('Ce34La34Al10Cu20Co2',''),('Ce20.4La47.6Al10Cu20Co2',''),('Ce6.8La61.2Al10Cu20Co2',''),('La68Al10Cu20Co2',''),
 ('Ca65Li6.46Mg5.54Zn23',2),('Ca65Li7.54Mg6.46Zn21',2),('Ca65Li8.62Mg7.38Zn19',2),('Ca65Li9.69Mg8.31Zn17',3),('Ca65Li9.96Mg8.54Zn16.5',5),('Ca65Li14.54Mg12.46Zn8',2),
 ('Yb70Zn20Mg10',1),('Yb65Zn20Mg15',1),('Yb62.5Zn20Mg17.5',2),('Yb64Zn20Mg15Cu1',2),('Yb69Zn20Mg10Cu1',2),('Yb65Zn20Mg10Cu5',2),('Yb58Zn20Mg15Cu7',2),('Yb62.5Zn15Mg17.5Cu5',4),
 ('Sr60Mg18Zn22',''),('Sr60Li11Mg9Zn20',''),('Sr60Mg20Zn15Cu5',''),('Sr40Yb20Mg20Zn15Cu5','')]
rows=[]
for i,(f,d) in enumerate(T1,1):
 decision='masked762, rods or plates' if i<=5 else 'strict9, same formula and diameter' if 23<=i<=25 else 'prior reserve, blank D' if i==31 else '>=4 elements'
 rows.append(audit(f,src(30),'at.%',f'Li 2010, p. 411, Table 1 row {i}',decision,d,'D critical size' if d else 'blank'))
assert len(T1)==34 and sum(r['n_elements']==3 for r in rows)==9
assert all(r['masked762']for r in rows[:5])
assert all(r['strict9'] and r['old_D_mm']==str(r['diameter_mm'])for r in rows[22:25])
assert rows[30]['old_day']or rows[30]['old_night']
csvout('li2010.csv',rows)
# Additional chemistry audit
L='La55Ni25Ga20 La55Ni20Ga25 La55Ni15Ga30 La55Co25Ga20 La55Co20Ga25 La55Co15Ga30 La60Ni20Ga20 La60Ni15Ga25 La60Ni10Ga30 La74Ni20Ga6 La74Ni18Ga8 La74Ni16Ga10'
for i,f in enumerate(L.split(),1):
 assert f in pg('LaRE')[2]
 rows.append(audit(f,src(20),'at.%',f'241902-2, Table I row {i}','melt-spun ribbon'))
for x in (0,4,8,15):
 f='Ce60Ni25'+(f'Al{15-x}'if x<15 else '')+(f'Ga{x}'if x else '')
 rows.append(audit(f,src(19),'at.%',f'sec. 2, Fig 1, x={x}','melt-spun ribbon, nozzle size is not D'))
for x in (0,2,4):
 rows.append(audit(f'Mg{85-x}Ca{8+x}Au7',src(25),'at.%',f'abstract, Fig. 1–2, x={x}','ribbon'))
for i,f in enumerate('Mg62.9Zn32.3Ca4.8 Mg63Zn30.2Ca4.5Ag2.3 Mg59.8Zn33.1Ca4.7Nd2.4 Mg59.3Zn32.4Ca4.8Yb3.5'.split(),1):
 rows.append(audit(f,src(24),'at.%',f'PDF p. 3, Table 1 row {i}','masked762'if i==1 else '>=4 elements'))
for el,xs in [('Sr',[0,.5,1,1.5,2]),('Cu',[1,2,3])]:
 for x in xs:
  v=Decimal(1)-Decimal(str(x))/100
  f=''.join(f'{k}{n*v:f}' for k,n in zip(['Ca','Mg','Zn'],[63,20,17]))+(f'{el}{x}'if x else '')
  rows.append(audit(f,src(11),'at.%',f'Experiment and Fig.1, {el}{x}','>=4 elements'if x else 'masked762',3,'test bar, possible crystallinity'))
for x in ('0','0.25','0.5','0.75','1','1.25'):
 v=Decimal(1)-Decimal(x)/100
 f=''.join(f'{k}{n*v:f}'for k,n in zip(['Mg','Zn','Ca'],[66,30,4]))+(f'Ga{x}'if x!='0' else '')
 rows.append(audit(f,src(28),'at.%',f'abstract and Fig.1, Ga{x}','>=4 elements' if x!='0'else 'masked762'))
rows.append(audit('Zn20Ca20Sr20Yb20Li11Mg9',src(29),'at.%','141913-1, right column','6 elements incl. Li and Mg','>=3','bound'))
for n in ('Y','Gd'):
 for x in (3,5,8):rows.append(audit(f'Mg{65-x}Li{x}Cu25{n}10',src(6),'at.%',f'Figs.1–2, x={x}, {n}','4 elements',2,'test specimen'))
rows.append(audit('Mg65Li2Cu18Ni5Y10',src(3),'at.%','Fig. 1c','5 elements',2,'test specimen'))


rows.extend([audit(f,src(i),'at.%',loc,wt) for i,f,loc,wt in [
(35,'Mg72Zn27Pt1','PDF p. 3, section 2','melt-spun ribbon, 150 microns'),
(35,'Mg72Zn27Ag1','PDF p. 3, section 2','ribbon, Ag segregates, masked762'),
(36,'Mg72Zn27Pt1','PDF p. 2, section 2','ribbon, cylindrical ingot crystalline'),
(36,'Mg72Zn27Cu1','PDF p. 2, section 2','ribbon, cylindrical ingot crystalline, masked762'),
(37,'Mg65Ca28Au7','PDF p. 3, section 2.1','ribbon, Mg64Ca27Au9 is the rounded EDX result, not a new nominal'),
(38,'Mg72Zn27Pt1','Methods, synthesis','melt spun, ribbon'),
(26,'La70Cu15Al15','Fig. 1, U','masked762, no D in figure'),
(26,'La70Co15Al15','Fig. 1, O','masked762, no D in figure'),
(26,'La70Ni15Al15','Fig. 1, N','masked762, no D in figure'),
(14,'Mg66Zn30Ca4','Experimental, glass powder','powder, Sn91Zn9 wt.% solder is a separate phase, masked762'),
(13,'Mg54Cu28Ag7Y11','Fig.1, M','4 elements, triangle Ag-M-Mg is a section of the tetrahedron'),
(2,'Yb62.5Zn15Mg17.5Cu5','Fig.1a','4 elements'),
(10,'Yb60Ca2.5Zn20Mg17.5','Fig.1','4 elements')]])

# Red square readings, from the full-resolution public image, without assigning units.
from PIL import Image
g=Image.open(D/'Ce41_gr4_lrg.jpg').convert('RGB')
assert g.size==(1673,1207),g.size
points=[(0,222,469.5),(1.5,304,380),(3,385,469.5),(5,494,559.5),(8.5,683.5,626.5),(10.5,792,649.5),(21.5,1389.5,694.5)]
def red(x,y):
 r,green,b=g.getpixel((round(x),round(y)))
 return r>180 and max(green,b)<105
ce=[]
for at,px,py in points:
 # Numerical sanity check: red edge pixels above and below the manually chosen centre.
 for dy in (-14,14):
  assert any(red(px+dx,py+dy+d)for dx in range(-11,12)for d in (-2,-1,0,1,2)),(px,py,dy)
 x=(px-222.5)*22/(1417-222.5)
 y=(694.5-py)*30/(694.5-21)
 assert abs(x-at)<.025 and abs(y-round(y))<.06
 f='Ce70Ga8.5'+('Cu'+f'{21.5-at:g}' if at!=21.5 else '')+('Ni'+f'{at:g}'if at else '')
 if at==0:
  reason='Cu only endpoint identity ambiguous between Ce70Ga10Cu20 (Fig. 3 reference) and Ce70Ga8.5Cu21.5 extrapolation, both masked'
  f=''
 else:
  reason='4 elements'if at<21.5 else 'graphical zero, no interpretation as a direct or censored numerical Dmax'
  rows.append(audit(f,src(41),'at.% assumed',f'Figs. 3-4, x={at}',reason))
 ce.append(dict(doi=load('seeds.json')[41],url=links['Ce41_gr4_lrg.jpg'],locator='Fig. 4, red square',x_px=px,y_px=py,Ni_pct_chart=round(x,3),x_nominal_pct=at,formula=f,ordinate=round(y,3),chart_integer=round(y),unit='not printed on graph',reason=reason))
csvout('ce41.csv',ce)
assert rows[-1]['formula']=='Ce70Ga8.5Ni21.5'
assert not any(rows[-1][k] for k in ('old_raw','old_day','old_night','strict9','masked762'))
csvout('crosswalk.csv',rows)
# Do not combine chemical components of a commercial master alloy.
import html
tab=(D/'ciaaw.html').read_text('utf8')
mass={}
for element in ['Mg','Li','Zn','Sn','Ca']:
 line=next(x for x in tab.splitlines() if '>'+element+'</td>'in x)
 cell=html.unescape(re.findall(r'<td>(.*?)</td>',line)[3])
 mass[element]=float(cell.split()[0])
def atomfrac(parts):
 n={k:float(v)/mass[k]for k,v in parts.items()}
 return {k:x*100/sum(n.values())for k,x in n.items()}
def massfrac(parts):
 w={k:float(v)*mass[k]for k,v in parts.items()}
 return {k:x*100/sum(w.values())for k,x in w.items()}
cases=[]
for m,wt,at,source in [('Mg',75,'Li',src(16)),('Mg',69.5,'Ca',src(24)),('Sn',91,'Zn',src(14))]:
 a=atomfrac({m:wt,at:100-wt})
 cases.append(dict(url=source,element_A=m,element_B=at,weight_A_pct=wt,weight_B_pct=100-wt,atomic_A_pct=round(a[m],6),atomic_B_pct=round(a[at],6),scope='precursor or powder only'))
csvout('weight.csv',cases)
am=cases[0]['atomic_B_pct']
comp=[]
for f,d in T1[16:22]:
 t=dict(chem(f))
 u={k:float(t[k])for k in ('Li','Mg')}
 z=sum(u.values());x=z*am/100
 comp.append(dict(formula=f,Dmm=d,LiMg_atpct=z,Li_atpct_printed=u['Li'],Li_atpct_if_75wt_Mg=round(x,6),delta_Li_atpct=round(u['Li']-x,6),Mg_wtpct_within_LiMg=round(massfrac(u)['Mg'],6)))
csvout('master_alloy.csv',comp)
def unequal(v):return sum(x!=y for x,y in itertools.combinations(v,2))
assert unequal([a['Dmm']for a in comp])==9
assert len({a['formula']for a in comp})==6
assert all(len(chem(a['formula']))==4 for a in comp)
assert max(abs(float(a['delta_Li_atpct']))for a in comp)<.02
assert all(len(chem(a['formula']))!=3 or a['masked762'] or a['strict9'] or not a['diameter_mm']for a in rows)
with open('round9/w11/lanthanides/reserve.csv','r',encoding='utf-8-sig')as p:reserve_cols=next(csv.reader(p))
with (D/'reserve.csv').open('w',encoding='utf-8-sig',newline='')as o:csv.writer(o,lineterminator='\n').writerow(reserve_cols)
with pm.open('round3/light/MgAgY.pdf')as doc:
 assert [' '.join(t.get_text().split())for t in doc]==pg('ETHsilver')
stats=dict(seeds=len(seedrows),crossref=sum(q['crossref']for q in seedrows),semantic=sum(q['s2']for q in seedrows),author_files=len(list(D.glob('au_*.json'))),bulk_hits={p.stem:len(load(p.name)['data'])for p in D.glob('bulk_*.json')},web_groups=len(load('search.json')),queries=len(qs),network=len(net),new_title_doi_keys=len(new),prior_indexes=len(allprior),excluded=len(blocked),accepted_systems=len(strict9),control='Ag-P-Pt',day=len(day),night=len(night),distinct_old_nominals=len(daykey|nightkey),source_rows=len(rows),light_prefilter=sum(r['light_search']for r in net),ternary_rows=sum(r['n_elements']==3 for r in rows),unmasked_ternaries=sorted({r['system']for r in rows if r['n_elements']==3 and r['system']not in more}),pseudo_ternary_n=6,pseudo_ternary_comparable_pairs=9,old_D_table_match=3,atomic_weights=mass,weights_url=links['ciaaw.html'],new_strict=0,reserve=0)
jsout('summary.json',stats)
print(json.dumps(stats,ensure_ascii=False))

def item(name,pgs):return ('round9/w12/alloys/'+name+'.pdf',links[name+'.pdf'],pgs)
evidence=[
 item('Tr1',[(2,'с. 410, §2','Для CaLi, Yb и Sr авторы указывают индукционную плавку в аргоне, медную форму, цилиндры, XRD. Для Ce, LaCe допускаются и пластины.'),(3,'с. 411, табл. 1','Пять значений в тройной Ce-системе, шесть в четверной Ca-системе и три в тройной Yb-системе. D у Sr пуст.')]),
 ('round9/w07/light/CaLi10.pdf','https://mmp.iphy.ac.cn/UpLoadFile/2010120609124273499.pdf',[(2,'с. 236, справа','Для лигатуры Mg–Li указано 75 масс.% Mg. Литьё пластин в медную форму.'),(3,'с. 237, рис. 1a','Для одного состава показаны стеклянный стержень Ø3 мм и пластина 2 × 15 × 50 мм. Для коррозии брали пластину.')]),
 item('Tr2',[(1,'с. 2593, §II','Для сплава Mg–Li указано 75 масс.% Mg. Все образцы отлиты в медную форму и достигают не менее 3 мм.'),(5,'с. 2597, табл. III','Составы с Li содержат и Mg. Параметры термические, столбца D нет.')]),
 item('Tr0',[(1,'141913-1, правая колонка','Лигатура Li55Mg45 даёт шесть элементов в образце с диаметром не менее 3 мм.')]),
 item('LaRE',[(2,'241902-1, правая колонка','Закалка ленты на колесе, контроль XRD и DSC.'),(3,'241902-2, табл. I, рис. 1','Девять тройных La–Ga–Ni и три La–Ga–Co. Температуры и релаксация, столбца D нет.')]),
 item('MDPIAg',[(2,'с. 2, §§2.1–2.2','Содержание Ca в лигатуре и чистота металлов в масс.%. Для номиналов есть отдельная таблица.'),(3,'с. 3, рис. 1, табл. 1','Первые стержни Ø2 мм, часть образцов Ø3 мм. Карта адаптирована из [9], из собственных четырёх составов один тройной.')]),
 item('MgZnPt24',[(3,'с. 3, §2','Два сплава Mg72Zn27M1, M = Pt, Ag. Спиннинг расплава, толщина ленты 150 мкм.')]),
 item('MgZnPt25',[(2,'с. 2, §2','Цилиндрическая форма для исходного кристаллического слитка. Аморфные образцы получены на колесе в виде лент.')]),
 item('MgAu26',[(3,'с. 3, §2.1, рис. 1','Образец Mg65Ca28Au7 получен как лента. Mg64Ca27Au9 — округлённый EDX того же материала.')]),
 item('Kaken',[(8,'третий блок','Zhao и Sato, Intermetallics 114, 106603. В отчёте библиография без новых результатов испытаний.')])]
blocks=[]
for path,url,pgs in evidence:
 with pm.open(path)as doc:
  for page,label,note in pgs:
   p=doc[page-1]
   render=f'{Path(path).stem}_{page}.jpg'
   assert (D/render).is_file()
   blocks.append(dict(source=path,url=url+'#page='+str(page),page=page,locator=label,render=render,doc_sha256=sha(path),image_sha256=sha(D/render),method='manual visual check',note=note))
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
jsout('extraction.json',dict(purpose='Selected visual evidence only, not full-document transcription',documents=len(evidence),reviewed_pages=len(blocks),tool='PyMuPDF',local=True,external_ocr=False,proof='blocks.jsonl'))
(D/'document.md').write_text('# Локаторы и визуальная проверка страниц\n\nПриведены краткие наблюдения при просмотре отобранных страниц.\n\n'+'\n\n'.join(f"### [{Path(b['source']).stem}, p. {b['page']}]({b['url']}) · [{b['locator']}]({b['render']})\n\n{b['note']}"for b in blocks)+'\n',encoding='utf8')

decisions=(D/'screen.txt').read_text(encoding='utf8').splitlines()
assert len(decisions)==len(seedrows)
status=[]
for i,s in enumerate(decisions):
 level,locator,note,asset=s.split('|')
 if asset:assert (D/asset).is_file()
 status.append(dict(index=i,url=src(i),level=level,locator=locator,note=note,asset=asset))
csvout('status.csv',status)

