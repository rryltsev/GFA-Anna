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
priors=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+list(pathlib.Path('round9').glob('w0[234]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}

initial=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
assert len(initial)==762 and len(mask)==790
assert not {'Al-Co-Tm','Al-Co-Lu','Mg-Sm-Zn'} & mask
assert {'Al-Cu-Zr','Al-Ni-Sm','Ca-Cu-Mg','Cu-Mg-Y'}<=mask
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

tm_file=Path('round3/light/Tm2.pdf')
assert sha(tm_file)=='09ee7566d06f24013142949293e3895b2f62fe8145b4e704ca059ce902854fa9'
tm_url='https://mmp.iphy.ac.cn/UpLoadFile/2010011716305873499.pdf'
tm_doi='10.1063/1.2908047'
lu_doi='10.1016/j.jnoncrysol.2008.07.012'
lu_url='https://www.sciencedirect.com/science/article/abs/pii/S002230930800481X'
assert load('TmApl.json')['message']['DOI']==tm_doi
assert load('LuCrossref.json')['message']['DOI']==lu_doi
assert load('LuOpenAlex.json')['open_access']['is_oa']==False
bulk=read('data/bulk.csv')
proxies=[dict(source=v['source'],row=v['source_row'],formula=v['formula'],secondary_mm=v['low'],secondary_doi=v['paper_doi'],status='not accepted')for v in bulk if v['formula']in ('Lu55Al25Co20','Tm55Al25Co20') and v['low']]
assert all(Decimal(v['secondary_mm'])==3 for v in proxies) and len(proxies)==6
write('proxies.csv',proxies)
write('requests.csv',[dict(number=69,doi=lu_doi,url=lu_url,priority='clarify conflict only',authors='H. B. Yu, P. Yu, H. Y. Bai',journal='J. Non-Cryst. Solids 354 (40–41), 4539–4542 (2008)',check='Table 1, Experimental, caption and labels of Fig. 1. Check separate rod diameter, composition, geometry and critical vs sample diameter. Earlier APL article reports 3 mm for Tm55, JNCS snippet reports 5 mm. XRD and DSC labels conflict for Lu55.')])
res=dict(system='Al-Co-Tm',formula='Tm55Al25Co20',kind='sample',Dmm='3',url=tm_url+'#page=2',locator='Yu et al., APL 92 (2008), 141906-1 method and right column, 141906-2 Fig. 1 upper line and Table I row 2. DOI '+tm_doi,note='Подтверждены диаметр 3 мм и аморфность по XRD. В тексте нет утверждения о предельном размере и точного описания формы. Сведения о 5 мм из JNCS отложены из-за расхождений. Единственный тройной состав Tm–Al–Co в таблице.',protocol='Yu2008_APL_arc_Ar_as_cast_XRD',asset='TmFig1.jpg',earlier_proxy='D08|D20|D12W|round3/light/Tm2.pdf')
assert set(res)==set(read('round9/w04/pd/reserve.csv')[0])
write('reserve.csv',[res])
tmrows=[dict(source='APL',doi=tm_doi,formula='Tm55Al25Co20',label='Tm55Al25Co20',diameter_text_mm=3,diameter_Fig1_mm=3,Tg_K=678,Tx_K=733,Tl_K=1180,locator='p. 141906-1 and 141906-2, Table I and Fig. 1',status='sample only'),
dict(source='APL',doi=tm_doi,formula='Tm39Al25Co20Y16',label='Tm39Al25Co20Y16',diameter_text_mm=5,diameter_Fig1_mm=5,Tg_K=664,Tx_K=735,Tl_K=1090,locator='p. 141906-1 and 141906-2, Table I and Fig. 1',status='quaternary')]
for i,(f,lab,why)in enumerate([('Lu55Al25Co20','Lu55Co20Y16','ambiguous XRD label, 91 at.%; compare blue DSC in Fig. 2'),('Lu39Al25Co20Y16','Lu39Al25Co20Y16','quaternary'),('Tm55Al25Co20','Tm55Al25Co20','ambiguous size, same group earlier APL says 3 mm'),('Tm39Al25Co20Y16','Tm39Al25Co20Y16','quaternary')],1):
 tmrows.append(dict(source='JNCS',doi=lu_doi,formula=f,label=lab,diameter_text_mm=5,diameter_Fig1_mm='',Tg_K='',Tx_K='',Tl_K='',locator='Open publisher abstract, Results and discussions first paragraph. Fig. 1 trace '+str(i)+' from top.',status=why))
write('LuTm_review.csv',tmrows)
mzs=[]
for i,f in enumerate('Mg74Zn22Sm4 Mg69Zn27Sm4 Mg79Zn17Sm4 Mg74Zn17Sm9 Mg69Zn22Sm9'.split(),1):
 assert sum(map(int,re.findall('[0-9]+',f)))==100
 mzs.append(dict(system='Mg-Sm-Zn',sample='MZS'+str(i),formula=f,morphology='wedge 50 x 30 mm, 5 to 10 mm thickness',XRD_Fig4_14=i in (1,2,4),SEM='crystals in centre'if i in(1,4,5)else'crystals throughout',source=sources['Gittins.pdf']['url'],locator='pp.32,42,78,83; Table 3.2, Figs.3.9 and 4.14',accepted=False))
write('wedge.csv',mzs)
import re,html,unicodedata
def plain(t):
 return unicodedata.normalize('NFKC',' '.join(html.unescape(re.sub('<.*?>',' ',t,flags=re.S)).split()))
def patparts(f):
 t=f.read_text('utf-8',errors='ignore')
 a=re.search('itemprop="description".*?<section itemprop="claims"',t,re.S)
 tt=plain(a[0]if a else t)
 ftitle=plain(re.search('<title>(.*?)</title>',t,re.S)[1]).split(' - Google Patents')[0]
 return ftitle,tt,t
ps={f.stem:patparts(f) for f in sorted(D.glob('*.html'))if re.match(r'[A-Z]{2}\d',f.stem)}

write('patents.csv',[dict(publication=k,title=v[0],url=sources[k+'.html']['url']) for k,v in ps.items()])
refs=[]
for x in load('LuCited.json')['data']:
 v=x['citingPaper'];refs.append(dict(citing_doi=v['externalIds'].get('DOI',''),title=v['title'],id=v['paperId']))
write('LuCiting.csv',refs)
blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf'
 if key=='Tm2':
  f='../../../round3/light/Tm2.pdf'; sources[f]={'url':tm_url}
 z=pm.open(D/f)
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=sources[f]['url'].split('/')[-1],url=sources[f]['url'],sha256=sha(D/f),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()

add('Tm2',[(1,'141906-1','text','Ti-gettered argon, arc melting, XRD Cu Kα. Tm55Al25Co20 and Tm39Al25Co20Y16 as cast with respective diameters 3 and 5 mm. No crystalline peaks reported within XRD resolution.'),(2,'141906-2','table','Table I row 2 Tg 678, Tx 733, Tl 1180 K. Fig. 1 explicitly labels Tm55 d=3 mm, Tm39 d=5 mm.')])
add('Gittins',[(41,32,'table','Table 3.2, MZS1–5 are ternary Mg–Zn–Sm alloys.'),(51,42,'figure','Fig. 3.9, 50 by 30 mm wedge. Thicknesses 5 and 10 mm.'),(87,78,'text','§4.3.1.3. Crystalline particles in the centre of MZS1, MZS4 and MZS5 and throughout MZS2 and MZS3.'),(92,83,'figure','Fig. 4.14, XRD peaks of MZS1, MZS2 and MZS4. No fully glassy section reported.')])
add('Guo2015',[(58,54,'text','§3.3. Critical Ø27 mm refers to Mg59.5Cu22.9Ag6.6Gd11, attributed to Ref. 13.'),(113,109,'text','7 mm Mg69Ni15Gd10Ag6 from Ref. 1. §5.3 uses 2 mm composites with Ti.')])
add('Park2008',[(2,20,'figure','Fig. 1. Ca65Mg15Zn20 cooling curves in a cone, Ø6, 10, 15 mm.'),(3,21,'figure','Fig. 2. XRD in sections Ø10, 10.5, 11 mm of Mg65Cu15Ag5Pd5Gd10, five elements.')])
add('REkr',[(3,16,'text','§3.1. RE56Al24TM20 as nominal base for substitution. Four and five component experimental systems.'),(6,19,'table','Table 1, five Dmax values 2,5,2,1,1 mm. Five elements per row.')])
add('Inoue92',[(1,937,'text','Mg–Cu–Y, diameter or thickness 1–7 mm. Excluded by historical mask.')])
add('CaAgJp02',[(1,81,'text','Ca67Mg19Cu14 at 2 mm and Ca57Mg19Cu24 above 4 mm by copper mold casting. Historical mask.')])
add('KRE',[(6,6,'table','§§0013–19, Table 1. Five multicomponent alloys, 2,5,2,1,1 mm.'),(7,7,'table','Table 2 compares mechanical properties of three alloys including Er56Al24Co20.')])
add('KRMg',[(6,6,'table','Table 1. Same Mg65Cu15Ag10Y10 tested by different procedures. Inequalities ≥10, <6, <1 mm.')])
add('InoueJst',[(29,29,'figure','§3-6 Figs. 1–2. Five elements in the Mg alloy and four in the Ca alloy. The Ca formula in the text differs from Fig. 2.'),(30,30,'text','Patent numbers, summaries and references. Nominal Ca and Mg alloy formulas differ from p.29.')])
add('MgJp04',[(2,2475,'table','Table 1. 7,7,7.5,8,9,7.5 mm in cone sections. Four or five elements.')])
add('KRMmJp',[(2,1396,'table','Table 1 and Fig. 2. Mischmetal in Mm55Al25Ni20. 2 mm rod includes crystalline phase.')])
add('JPCAP',[(5,5,'table','Table 1. Three masked Zr-Cu-Al compositions at 12, 14, 14 mm, remaining Zr-Cu-Ni-Al.'),(6,6,'figure','Fig.1 CAP type casting schematic.'),(7,7,'figure','Fig.2 Comparative samples.')])
initial=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
z=pm.open(D/'PolyU.pdf')
audit=[];total=0
for pid in range(180,198):
 t=' '.join(z[pid-1].get_text().split()).split('(mm) ')[1]
 ms=re.findall(r'(\S+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)(?:\s+|$)',t)
 assert len(ms)*5==len(t.split())
 total+=len(ms)
 for n,(f,tg,tx,tl,d)in enumerate(ms,1):
  keys=sorted(set(re.findall('[A-Z][a-z]?',f)))
  if len(keys)==3: audit.append(dict(page=pid,print_page=pid-30,row=n,system='-'.join(keys),formula=f,secondary_mm=d,Tg_K=tg,Tx_K=tx,Tl_K=tl,in762='-'.join(keys)in initial,in790='-'.join(keys)in mask))

assert total==669 and len(audit)==181
work=[r for r in audit if not r['in762']]
extra=[r for r in work if not r['in790']]
assert len(work)==8 and len(extra)==2 and len({v['system']for v in work})==8
for r in work:
 for src in ('D08','D20','D12W'):
  candidates=[v for v in bulk if v['source']==src and v['formula']==r['formula'] and v['low']]
  if src!='D12W':assert any(Decimal(v['low'])==Decimal(r['secondary_mm'])for v in candidates)
  r[src+'_row_mm']='|'.join(str(v['source_row'])+'='+v['low']for v in candidates)
 r['primary']=False
write('PolyU_after762.csv',work)
write('PolyU_after790.csv',extra)
write('PolyU_trace.csv',[{k:r[k]for k in ('page','print_page','row','system','in762','in790')} for r in audit])
where={k:[]for k in sorted(mask-initial)}
for f in [Path('round8/light/excluded.csv'),Path('round8/Резерв.csv')]+sorted(priors):
 for r in read(f,';' if f.name=='Резерв.csv'else ','):
  name=r.get('system')or r.get('Система','')
  if name in where and f.as_posix()not in where[name]:where[name].append(f.as_posix())
assert all(where.values())and len(where)==28
write('mask_plus28.csv',[dict(system=k,previous_files='|'.join(v),PolyU_n=sum(c['system']==k for c in work),PolyU_formulas='|'.join(c['formula']for c in work if c['system']==k),PolyU_mm='|'.join(c['secondary_mm']for c in work if c['system']==k)) for k,v in where.items()])
print('PolyU',total,len(audit),len(work),len(extra))
add('PolyU',[(180,150,'table','Appendix II. CTTs and Dmax of 669 BMGs.'),(183,153,'table','Row 35 Nd55Al25Co20 2 mm.'),(187,157,'table','Rows 10,11,14,22,23 RE55Al25Co20 with Tb,Dy,Ho,Lu,Tm. All five are 3 mm.'),(189,159,'table','Row 21 Sm55Al25Co20 4 mm.'),(191,161,'table','Row 19 Pr55Al25Co20 5 mm.')])
add('Wang2012',[(26,511,'table','Table 1. Lu55Al25Co20 elastic properties linked to [119].'),(129,614,'table','Table 19. 3 mm for Tm55 and Lu55. Table-wide refs [138,332].'),(157,642,'reference','[118] APL 141906. [119] JNCS 354, 4539.'),(158,643,'reference','[138] S. Li et al. without Tm or Lu in RE list.'),(162,647,'reference','[332] Adv Mater 21, 4524, by W.H. Wang.')])
add('Wang2009',[(4,4527,'table','Table 1 lists Ln-Al-Co systems including Lu and Tm, without individual Dmax.')])
add('Zinc',[(2,1868,'figure','Table 1, Fig. 1. Zn40Mg11Ca31Yb18 cylinders up to 2 mm. Four elements.')])
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'citations',len(refs),'PDF pages',len(blocks),'reserve',1)



