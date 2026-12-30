"""Offline audit. Reads frozen catalog inputs. Writes only beside this script."""
from pathlib import Path
from decimal import Decimal
import json,csv,hashlib,sys,re
D=Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,delim=','):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=delim))
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def js(name,obj):(D/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def load(name):return json.loads((D/name).read_text(encoding='utf-8-sig'))
mask=set((B/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask|={r['system']for r in read(B/'round8/light/excluded.csv')}
mask|={r['Система']for r in read(B/'round8/Резерв.csv',';')}
old={r['formula']for r in read(B/'round9/light/reserve.csv')}
D06={r['reference'].lower() for r in read(B/'data/bulk.csv') if r['source']=='D06'}

old|={r['formula'] for r in read(B/'round9/w02/light/reserve.csv')}
doi='10.1016/j.scriptamat.2014.06.002'
assert load('LawsFull.json')['full-text-retrieval-response']['coredata']['prism:doi']==doi
assert doi not in D06
legacy=[]
def prior(f,url,purpose):
 p=B/f
 assert p.is_file()
 legacy.append(dict(path=f,url=url,sha256=sha(p),size=p.stat().st_size,note=purpose))
for n,t in enumerate([
'Composition map with crosses of various sizes. No visible calibration or shape legend.',
'DSC, no rod or critical diameter labels.',
'3a Ø1 mm Mg85.35Ni9.09Ca5.56. 3b–d wedge profiles for this alloy, Mg86Ni10Ca4, Mg85Ni5Ca10.',
'4b mechanical test on injection cast Ø1.2 mm rods, Mg85.35Ni9.09Ca5.56.',
],1):
 name='round6/light/mgca%d.jpg'%n
 m=json.loads((B/(name+'.meta.json')).read_text(encoding='utf-8-sig'))
 assert m['sha256']==sha(B/name)
 prior(name,m['source'],t)
prior('round5/light/KR100638341B1.pdf','https://patents.google.com/patent/KR100638341B1/ko','A cone and injection molds, only censored sizes')
prior('round5/light/CaMgNi_excluded.tsv','','Ten prior censored observations, no new assignments')
prior('round6/light/UNSW-MgCa-bundles.json','https://hdl.handle.net/1959.4/unsworks_35776','Zero attached bundles')
assert not json.loads((B/'round6/light/UNSW-MgCa-bundles.json').read_text(encoding='utf-8-sig'))['page']['totalElements']
older=next((B/'expansion/rare').glob('Electron_band_*pdf'))
prior(older.relative_to(B).as_posix(),'https://doi.org/10.1038/s41598-017-03643-7','p.9 cites Ø1.2 mm in discussion of compression, no Dmax statement')
write('reused.csv',legacy)
rows=[
 dict(system='Ca-Mg-Ni',formula='Mg85.35Ni9.09Ca5.56',kind='sample',Dmm='1.2',url='https://doi.org/'+doi,locator='Fig. 4b, compression specimens. Fig. 3a, XRD at 1 mm',note='Прямо подписаны инжекционные стержни 1,2 мм для сжатия. Дифракция подтверждена при 1 мм. Jilani, с. 62, 70 и Laws 2017, с. 9 также упоминают 1,2 мм. Максимум не установлен.',protocol='Laws2014_injection',asset='../../../round6/light/mgca4.jpg',earlier_proxy='Jilani2021 T2.12 [211]'),
 dict(system='Ca-Sn-Zn',formula='Ca60Sn10Zn30',kind='bound',Dmm='>=10',url='https://patents.google.com/patent/CN102115854A/zh',locator='PDF pp. 5–6, §§0023–0026, 0043–0045, Example 2 A2. PDF p. 8, Fig. 1 B',note='Литьё в водоохлаждаемую медную форму. Пруток Ø10×100 мм, состав ICP-AES, авторы по XRD относят A2 к аморфным. Глубина отбора не указана. В табл. 1 с. 7 значение 9 мм относится к клину §§0046–0047.',protocol='CN102115854A_gravity_Cu_XRD',asset='CN102115854A_5.jpg',earlier_proxy='')]
for x in rows:
 f=x['formula']
 assert '-'.join(sorted(re.findall(r'[A-Z][a-z]?',f)))==x['system']
 assert x['system']not in mask and f not in old and (D/x['asset']).exists()
 assert sum(Decimal(t)for t in re.findall(r'[0-9.]+',f))==100
assert len(set((x['formula'],x['protocol'])for x in rows))==len(rows)
write('reserve.csv',rows)
sec=[]
for f,d,t in [('Mg85.35Ni9.09Ca5.56','1.2','Rod size verified by original Fig. 4b, one count in reserve.csv'),('Mg86Ni9Ca5','1.1','1.1 mm mold absent from Jilani p.70, no primary rod size verified'),('Mg86Ni8Ca6','1','Only DSC identified by formula in original Fig. 2, no primary rod size verified')]:
 sec.append(dict(system='Ca-Mg-Ni',formula=f,rod_mm_as_reviewed=d,source='https://doi.org/10.26190/unsworks/3985',locator='p. 62, Table 2.12, ref. 211',primary_doi=doi,note=t,exact_Dmax=0))
write('secondary.csv',sec)
with pm.open(D/'Jilani.pdf') as z:
 a=z[96]
 assert a.get_images()[0][0:4]==(797,0,709,600)
 m=a.get_image_rects(797)[0]
 if not (D/'JilaFigure.png').exists():pm.Pixmap(z,797).save(D/'JilaFigure.png')
 clip=pm.Rect(m.x0+260/709*m.width,m.y0+310/600*m.height,m.x0+345/709*m.width,m.y0+369/600*m.height)
 if not (D/'JilaDetail.png').exists():a.get_pixmap(matrix=pm.Matrix(9*709/m.width,9*600/m.height),clip=clip).save(D/'JilaDetail.png')
marks=[]
for f,x,y,s in [('Mg85.35Ni9.09Ca5.56',306,346,43),('Mg86Ni9Ca5',306,332,35),('Mg86Ni8Ca6',325,332,35),('Mg86Ni10Ca4',281,333,35)]:
 marks.append(dict(tentative_formula=f,center_709x600_x=x,center_709x600_y=y,width_incl_border_709x600=s,
  center_266x225_x=round((x+.5)*266/709-.5,1),center_266x225_y=round((y+.5)*225/600-.5,1),
  width_incl_border_266x225=round(s*266/709,1),uncertainty_px_266x225='1–2',source='JilaFigure.png',detail='JilaDetail.png',
  status='approximate location only. Overlap. No assigned Dmax'))
write('marks.csv',marks)
refs=load('JilaniPd.json')['message']['items'][0]['reference']
assert refs[16]['DOI']==doi and 'unpublished' in refs[17]['unstructured']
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
for k in ['Laws','AIP']:
 refs={}
 for x in load(k+'sscit.json')['data']:
  v=x['citingPaper']
  doi=v.get('externalIds',{}).get('DOI','').lower()
  refs[doi or v['paperId']]=dict(primary=k,doi=doi,title=v.get('title'),semantic_scholar=v['paperId'],opencitations='')
 for x in load(k+'oc.json'):
  for doi in re.findall(r'doi:([^ ]+)',x['citing']):
   refs.setdefault(doi.lower(),dict(primary=k,doi=doi.lower(),title='',semantic_scholar='',opencitations=''))['opencitations']=x['oci']
 cit.extend(refs.values())
write('citing.csv',cit)
blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf';z=pm.open(D/f)
 stream=D/(key+'Streams.json')
 orig=load(stream.name)['_embedded']['bitstreams'][0]['name'] if stream.exists() else sources[f]['url'].split('/')[-1]
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=orig,url=sources[f]['url'],sha256=sha(D/f),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()
add('Jilani',[
 (1,'cover','metadata','Sidra Jilani. UNSW, 2021, doi 10.26190/unsworks/3985, CC BY-NC-ND 3.0 AU. Repository cover precedes thesis.'),
 (83,57,'table','Table 2.12 starts. Mg82.5Ni15Ca2.5 [161] is a ribbon.'),
 (87,61,'table','Table 2.12 continued. Bulk subsection identifies casting size, specimen details, reference.'),
 (88,62,'table','Table 2.12 (continued). Composition / Casting Size / Details / Ref.\n\nMg85.35Ni9.09Ca5.56 / 1.2 mm dia / Rod / [211]\n\nMg86Ni9Ca5 / 1.1 mm dia / Rod / [211]\n\nMg86Ni8Ca6 / 1 mm dia / Rod / [211]'),
 (96,70,'text','Review mentions 1 mm and 1.2 mm copper molds, inverted injection casting and an amorphous Mg85.35Ni9.09Ca5.56 alloy. It does not mention a 1.1 mm mold. Crosses encode critical casting size.'),
 (97,71,'figure','Fig. 2.29 reproduces the Mg-rich corner of Fig. 1 of ref. 211. No numerical scale for symbol size.'),
 (185,159,'text','Cites [211] and [307] on Mg–Ni–Ca and Mg–Ni–Yb, respectively. No diameter data for the latter.'),
 (188,162,'methods','Reported Dc in Table 5.5 was calculated via Eq. 4.1. Wedge shown in Fig. 5.7.'),
 (189,163,'table','Mg–Pd–Ca and Mg–Pd–Yb. Zc and Dc in micrometres. First pair 530 and 757, consistent with a conversion factor 1/0.7.'),
 (285,259,'reference','[211] Laws et al. Scripta Materialia 88, 37–40 (2014).'),
 (291,265,'reference','[307] Shamlaye et al. Mg–Ni–Yb manuscript submitted to Acta Materialia.')])
add('Cao',[(6,'v','reference','Item 8 lists a submitted manuscript for #09. No table on that page.')])
add('Shamlaye',[(7,'v','reference','Item 7 lists the same submitted manuscript for #09.')])
add('Biletska',[(95,86,'methods','Section 4.5.2, three Mg–Ni–Gd alloys tested as 1.5 mm rods.'),(96,87,'text','Crystalline fractions of 18, 30 and 54%. The three rods are composites.')])
add('Laws',[(9,'vi','text','Abstract. Mg65Cu25Y10 and Ca65Mg15Zn20, both masked.')])
add('ETHother',[(148,129,'text','D. Granata, ETH Zürich 2015. Mg–Ni–Ca from the literature, new alloy systems proposed for future work.')])
add('Park09',[
 (1,181,'metadata','E.S. Park, D.H. Kim, Korea Foundry Society, vol. 29, issue 4 (2009).'),
 (2,182,'table','§2 실험 방법. 콘 모양의 구리 몰드 15–6 mm, 높이 45 mm. 인젝션 캐스팅 1–5 mm, 높이 65 mm. Table 1, Ca60Mg25Ni15, Dmax 13, Ref. 11.'),
 (3,183,'figure','Fig. 2 and §3.1 illustrate the cone for Ca65Mg15Zn20. Diameter alone does not specify the sample geometry.'),
 (6,186,'reference','Ref. 11: Park and Kim, Applied Physics Letters 86, 201912 (2005).')])
add('review',[(2,20,'figure','Park and Kim on conventional casting, Fig. 1 cone Ø6–15 mm for Ca65Mg15Zn20.')])
add('Amiya',[(1,2578,'methods','Ca–Mg–Ag and Ca–Mg–Ag–Cu rods, copper mold, XRD.'),(2,2579,'figure','Fig. 2 x = 10, 15, 20, 25 and 30 in Ca(80−x)Mg(x)Ag20 at 2 mm. Fig. 3 for Ca60Mg20Ag20 only. Masked Ag–Ca–Mg.')])
add('CN102115854A',[
 (5,5,'methods','[0023]–[0026] 实施例2。重力浇铸，水冷铜模，Φ10 毫米、长 100 毫米，A2。ICP-AES，Ca60Sn10Zn30。'),
 (6,6,'text','[0043]–[0045] XRD 分析，图 1 中 A2 漫散峰 B，非晶态。[0047] 临界尺寸另用楔形试样。'),
 (7,7,'table','[0047] 楔形试样。[0053] 表 1，序号 A2，临界尺寸 9 mm，Tg 375 °C。'),
 (8,8,'figure','图 1。2θ 角/度，强度。A2 对应 B 曲线（下方第二条）。')])
blocks.append(dict(id='Laws2017-10',document=legacy[-1]['path'],page=10,print_page=9,order=1,type='text',content='Mechanical performance: Ø1.2 mm Mg-rich Mg–Ni–Ca glass, ref. 14. No explicit maximum.',asset='Laws2017_10.jpg'))
docs.append(dict(name=legacy[-1]['path'],original=older.name,url=legacy[-1]['url'],sha256=sha(older),pages=12,requested=[10],reviewed=[10],gaps=[],method='builtin_vlm',reason='Local recheck of previous document',scope='Targeted evidence',checks='Diameter and context'))
th=[]
for f in sorted(D.glob('*Streams.json')):
 n=f.name.replace('Streams.json','');m=load(f.name)['_embedded']['bitstreams'][0];p=D/(n+'.pdf')
 with pm.open(p) as z:
  t=' '.join(z[0].get_text().split());doi0=re.search(r'10\.26190/unsworks/\d+',t).group()
  hits=[]
  for i,page in enumerate(z,1):
   if re.search(r'Mg[/\-\s–−,]*Ni[/\-\s–−,]*Ca|Ca[/\-\s–−,]*Mg[/\-\s–−,]*Ni|Mg\d{2}\.?\d*\s*Ni\d\.?\d*\s*Ca|Mg\s*[-−–]\s*Ca\s*[-−–]\s*Ni',' '.join(page.get_text().split()),re.I):hits.append(i)
  th.append(dict(author=n,doi=doi0,pages=len(z),text_hits=','.join(map(str,hits)),original=m['name'],repository_size=m['sizeBytes'],size_with_cover=p.stat().st_size,local_sha256=sha(p),terms='CC BY-NC-ND 3.0 AU'))
write('UNSW.csv',th)
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
assert len({v['id']for v in blocks})==len(blocks)
checked=[json.loads(line) for line in (D/'blocks.jsonl').read_text('utf8').splitlines()]
assert checked==blocks
md=(D/'document.md').read_text('utf8')
for doc in docs:
 assert [v['page']for v in blocks if v['document']==doc['name']]==doc['reviewed']==doc['requested']
 assert doc['reviewed']==sorted(set(doc['reviewed']))
for v in blocks:assert (D/v['asset']).exists() and v['asset']in md and v['content']in md
write('assets.csv',[dict(document=v['document'],page=v['page'],asset=v['asset'],sha256=sha(D/v['asset']))for v in blocks])
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'citations',len(cit),'PDF pages',len(blocks),'reserve',len(rows))



