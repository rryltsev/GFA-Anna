"""Offline audit. Reads frozen catalog inputs. Writes only beside this script."""
from pathlib import Path
from decimal import Decimal
import json,csv,hashlib,sys,re,os,pathlib,collections,html
D=Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(name,obj):(D/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def load(name):return json.loads((D/name).read_text(encoding='utf-8-sig'))
os.chdir(B)
def read(f,d=','):
 with open(f,encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r,delimiter=d))
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
mask=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask|={r['system']for r in read('round8/light/excluded.csv')}
mask|={r['Система']for r in read('round8/Резерв.csv',';')}
priors=list(pathlib.Path('round9').glob('*/reserve.csv'))+list(pathlib.Path('round9').glob('w0[23]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}
old={}
for p in ['expansion','round3','round4','round5','round6','round7','round8','round9']:
 for f in pathlib.Path(p).rglob('*'):
  if f.as_posix().startswith('round9/w'): 
   if f.parts[1] not in ('w02','w03'):continue
  if f.is_file()and f.suffix.lower() in ['.htm','.html','.pdf','.txt','.xml'] and f.stat().st_size>1100 and (m:=re.search(r'((?:KR|US|WO|JP|EP|CN|DE|FR|RU|CA|AU|TW|CH)\d{6,11})([A-Z]\d?)?',f.name)):
   old.setdefault(m[1], []).append(f)

def pats():
 ps={}
 for f in D.glob('*.jsonl'):
  if f.stem in ('blocks','download'):continue
  for line in f.read_text('utf8').splitlines():
   j=json.loads(line)
   for a in j['results']:
    m=re.search('patents.google.com/patent/([A-Z]{2}[0-9]{5,11}[A-Z][0-9]?)/([a-z]+)',a)
    if m:ps[m[1]]=a.split(' (http')[0].strip()
 return ps
def oldname(k):return re.match('[A-Z]{2,3}[0-9]+',k)[0]in old

def full(t):return html.unescape(' '.join(re.sub('<.*?>',' ',t,flags=re.S).split()))
def title(f):
 t=f.read_text('utf-8',errors='ignore')
 z=re.search('<title>(.*?)</title>',t,flags=re.S)
 return (' '.join(z[1].split())if z else '').split(' - Google Patents')[0]
related={}
for k,ps in old.items():
 for f in ps:
  if f.suffix in ('.htm','.html') and re.search(r'\bgold|Au-|Ag-|silver|amorphously solidifying noble metal|Amorphous alloy$',title(f), re.I):
   related[f.name]=f;break
for f in D.glob('*.html'):
 if f.stem!='Caltech2005':related[f.name]=f
cites={}
for f in related.values():
 t=f.read_text('utf8',errors='ignore')
 for row in re.findall(r'<tr[^>]*?itemprop="(?:backwardReferences|forwardReferences|similarDocuments|alsoPublishedAs|countryStatus|familyApplications|familyToFamily[^"]*)"[^>]*>.*?</tr>',t,re.S):
  m=re.search(r'/patent/([A-Z]{2}[A-Z]?[0-9]{4,11}[A-Z][0-9]?)/',row)
  if not m:continue
  c=' '.join(full(row).split())[:294]
  if re.search(r'(?i)\bgold|\bsilver|\bAu[-–]|\bAg[-–]|[ -]gold |\bgold |金基|银基|金系|銀基|金属ガラス|noble metal|precious metal|karat|Au\s*(?:alloy|base)|jewelry|jewellery|珠宝|金合金',c):
   e=cites.setdefault(m[1],dict(cite=c,origins=[]));e['origins'].append(f.name)

rs={}
for p in D.glob('crossref*.json'):
 for v in json.loads(p.read_text('utf8'))['message']['items']:
  title=v['title'][0]if v.get('title')else ''
  if re.search(r'(?:\b(?:Au|Ag|gold|silver)\b|Au\d|Ag\d)',title,re.I) and re.search('glasses|metallic glass|amorphous|BMG',title,re.I):rs[v['DOI']]=title

write('related.csv',[dict(publication=k,citation=v['cite'],origins='|'.join(sorted(set(v['origins'])))) for k,v in sorted(cites.items())])
write('seed_files.csv',[dict(name=f.name,path=f.as_posix() if not f.is_absolute() else f.relative_to(B).as_posix(),sha256=sha(f)) for f in related.values()])
write('patents.csv',[dict(publication=k,title=v,basename_seen=oldname(k)) for k,v in sorted(pats().items())])
write('crossref.csv',[dict(doi=k,title=v)for k,v in sorted(rs.items())])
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

cit=[]
for fi in ('AuBMGcit','AgMGCAcit','AuCalCit','AgSwapCit'):
 for x in load(fi+'.json')['data']:
  v=x['citingPaper']
  cit.append(dict(primary=fi,doi=(v.get('externalIds') or {}).get('DOI',''),title=v.get('title'),semantic_scholar=v['paperId']))
write('citing.csv',cit)
with (D/'reserve.csv').open('w',encoding='utf-8-sig',newline='')as f:csv.writer(f,lineterminator='\n').writerow(['system','formula','kind','Dmm','url','locator','note','protocol','asset','earlier_proxy'])
t=read('round9/catalog/leads.csv')
s={'R11':read('round9/catalog/r11_Alloys_Dataset_Supplementary_filesA_.csv'),'R21':read('round9/catalog/r21_features_trainset_all.csv')}
checked={}
for v in t:
 if 'Ag' not in v['system'] and 'Au' not in v['system']:continue
 k=v['source']
 row=s[k][int(v['row'])-2]
 f=v['formula'].replace(' ','')
 assert v['system']not in mask
 assert f.lower()==row['Alloy' if k=='R11'else 'pretty_formula'].lower(),(v,f)
 assert Decimal(row['Dmax' if k=='R11'else'D_max'])==Decimal(v['label_mm'])
 r=checked.setdefault(f,dict(system=v['system'],formula=f))
 assert k+'_row' not in r
 r.update({k+'_row':v['row'],k+'_label_mm':v['label_mm'],k+'_possible_proxy':v['possible_proxy']})
single={(i,10)for i in (10,20,30,40,50)}|{(15,6),(20,6),(25,6)}
double={(40,8),(55,8),(35,7),(45,7)}|{(i,6)for i in (30,35,40,45,50,55)}|{(i,5)for i in (35,40,45,50,55)}|{(i,4)for i in (35,40,45,50)}|{(i,3)for i in (40,45,50)}
assert len(checked)==44
for f,r in checked.items():
 assert Decimal(r['R11_label_mm'])==Decimal('0.1')
 assert Decimal(r['R21_label_mm'])==Decimal('0.1'if f=='Ag10Ce6Cu84'else'0.2')
 m=''
 if r['system']=='Ag-Ce-Cu':
  x,y,z=map(int,re.findall(r'\d+',f))
  assert x+y+z==100 and ((x,y)in single|double or (x,y)==(10,6)),f
  m='open'if (x,y)in single else 'double'if (x,y)in double else 'filled'
 r.update(marker_1994=m,comparison='CuAgCe.pdf p.229 Fig.5 melt-spun ribbon, composition match only'if m else '',accepted=False)
import pandas as pd
f='round9/catalog/ci4c00873_si_002.xlsx'
assert sha(Path(f))=='d1b9d336c5db44a6386e6509839fdf235ef0d7b253c931936946f595fea7a5f3'
a=pd.read_excel(f,sheet_name='Dmax')
h=pd.read_excel(f,sheet_name='GFA')
h['GFA_row']=h.index+2
a['Dmax_row']=a.index+2
b=h.merge(a,on='Alloy Formula',how='left',validate='1:1',sort=False)
def acslookup(f):
 row=b[b['Alloy Formula']==f]
 assert len(row)==1
 v=row.iloc[0]
 assert v['Phase Formation']=='RMG' and str(v['Dmax'])=='0.1'
 return dict(ACS_GFA_row=int(v.GFA_row),ACS_Dmax_row=int(v.Dmax_row),ACS_role=v['Phase Formation'],ACS_label_mm=v.Dmax)
for f,r in checked.items():
 r.update(acslookup(f))
flags=[]
for v in t:
 if v['source']!='R21'or Decimal(v['label_mm'])!=Decimal('0.1'):continue
 f=v['formula'].replace(' ','')
 row=s['R21'][int(v['row'])-2]
 assert f==row['pretty_formula'] and Decimal(row['D_max'])==Decimal('0.1') and v['possible_proxy']=='False'
 flags.append(dict(system=v['system'],formula=f,R21_row=v['row'],R21_label_mm=v['label_mm'],R21_possible_proxy=v['possible_proxy'],**acslookup(f)))
assert len(flags)==11
write('R21_unflagged.csv',flags)
orig=[r for r in t if r['possible_proxy']=='False']
after=[r for r in orig if not(r['source']=='R21' and Decimal(r['label_mm'])==Decimal('0.1'))]
def counts(rows):return len(rows),len({r['formula']for r in rows}),len({r['system']for r in rows})
assert counts(orig)==(90,38,22) and counts(after)==(79,27,16)
print('unflagged rows, formulas, systems before and after R21 cross-check',counts(orig),counts(after))
write('catalog_checked.csv',list(checked.values()))
print('markers',collections.Counter(r['marker_1994']for r in checked.values()))
u=[]
for i,f in enumerate('Au80Cu10Y10 Au80Cu10Nd10 Ag80Cu10Nd10 Ag84Cu6Nd10 Ag75Cu10Y15 Ag80Cu10Y10 Ag75Cu10Gd15 Ag80Cu10Dy10'.split(),1):
 u.append(dict(publication='US5593514A',locator='Example '+str(i),formula=f,foil_um='',geometry='hammer-anvil quench, no rod'))
for i,(f,w)in enumerate(zip('Au74Cu2Y8Al15Sn1 Au72Cu3Y8Al16Pd1 Au72.5Cu2Y9Al15.5Pd1 Au71.5Cu2Y9Al15.5Pd2 Au69.5Cu2Y9Al15.5Pd4 Au72Y8Al10Pd10 Au71.5Y9Al15.5Pd4 Au70Cu2Y8Al10Pd10'.split(),[41,51,67,43,68,46,69,63]),1):
 u.append(dict(publication='US20150344999A1',locator='Table 1 row '+str(i),formula=f,foil_um=w,geometry='splat, 4 or 5 components'))
assert all(sum(map(Decimal,re.findall('[0-9.]+',v['formula'])))==100 for v in u)
write('nonrod.csv',u)
blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf'
 if key=='Jilani':
  f='../../w03/light/'+f
  sources[f]={'url':'https://doi.org/10.26190/unsworks/3985'}
 p=D/f;z=pm.open(p)
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=sources[f]['url'].split('/')[-1],url=sources[f]['url'],sha256=sha(p),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()

add('US5593514',[(6,'3–4','text','Examples 1–4. Hammer and anvil, XRD, DSC. 6 mm bend radius.'),(7,'5–6','text','Examples 5–8 hammer quench. Examples 9–12 four elements. Example 13 Ru75Zr12.5B12.5.')])
add('US20150344999A1',[(6,3,'table','§0071–76 Table 1. Eight foil samples, Y only among RE, four or five elements.'),(7,4,'methods','§0077 splat between Cu platens, diameter 10–20 mm, thickness 10–100 μm.')])
add('US20170241003A1',[(45,22,'table','Table 1 §0486–89. AuCuAgPdSi with optional Zn, 3/4 mm quartz, primary Au crystals.'),(48,25,'table','Table 2 §0508–9. Au65.2Cu22.4Ag12.4 crystalline XRD, D N/A. Five elements elsewhere.'),(61,38,'table','Table 12 §0586. Examples 5–20 have at least five elements.')])
add('US12054819B1',[(7,'3–4','table','Table 1. Examples 5–8 Au–Ag–Ge–Si plus optional Pd and Bi. Comparison 1 Au76.9Ge13.65Si9.45.'),(8,'5–6','table','Table 2. Comparison 1 splat 20 μm. 2/3/5/7 mm values only for multicomponent alloys.')])
add('US20080185076A1',[(4,3,'text','§§0049–59. Lower bounds 4 and 1 mm for multicomponent examples. Totals 108 and 103 at.% in two nominal formulas.')])
add('JP2011001618A',[(7,7,'table','§0033–34 表1。Au50Cu33Si17 は dc < 1 mm。Au–Cu–Ag–Si は 5, 4, 5, 4, 3 mm。'),(9,9,'table','§0049 表2。四元系または五元系。')])
add('CuAgCe',[(1,227,'methods','§II. Single roller ribbons 1 mm wide and ~0.02 mm thick. XRD, TEM, SEM and DSC.'),(2,228,'figure','Figs.1 and 3. Ribbon XRD, Ag25–45 Ce6.'),(3,229,'figure','Fig.5. Ag10 Ce6 filled marker. Other 25 catalog matches show single or double open circles.')])
add('SCHapl05',[(2,'061912-2','table','Table I, Figs.1–2. Only ternary Au55Cu25Si20, 0.5 mm. Remaining rows 4–5 elements.')])
add('AuLow',[(2,1291,'table','Table 1. Seven Au–Si–Cu–Ag–Pd rows. Fig.3 XRD 5 and 6 mm rods.')])
add('Fiore',[(3,2,'figure','Fig.2. Truncated cone Ø1–5 mm, 50 mm high.'),(5,4,'text','A5 Au49Ag5.5Pd2.3Cu26.9Si16.3 3 mm, A5Ti 2.1, A5In 2.3 mm.')])
add('Jilani',[(225,199,'figure','Fig.6.15 wedge, factor 0.7.'),(227,201,'table','Table 6.4. Three Ag–Au–Si alloys, equivalent diameters missing, <57 and <57 μm. Other rows more than three components.')])
print('patents',len(pats()),'related',len(cites),'crossref',len(rs),'seeds',len(related))
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'citations',len(cit),'PDF pages',len(blocks),'reserve',0)



