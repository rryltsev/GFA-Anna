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
catalog=B/'round9/catalog'
r11=read(catalog/'r11_Alloys_Dataset_Supplementary_filesA_.csv')
r21=read(catalog/'r21_features_trainset_all.csv')
records=[]
for origin,i,f,d,decision in [('R11',1845,'Mg65Cu25Sm10',5,'same_observation'),('R21',251,'Mg65Cu25Sm10',5,'verified_once'),('R21',6351,'Pr65Co25Al10',4,'diameter_unverified'),('R21',6352,'Nd65Co25Al10',3,'diameter_unverified')]:
 formula,label=(r11[i-2]['Alloy'],r11[i-2]['Dmax'])if origin=='R11'else(r21[i-2]['pretty_formula'],r21[i-2]['D_max'])
 assert f.lower()==formula.lower()and Decimal(label)==d
 system='-'.join(sorted(re.findall('[A-Z][a-z]?',f)))
 assert system not in mask and f not in old
 assert sum(Decimal(t) for t in re.findall('[0-9.]+',f))==100
 doi='10.1016/j.intermet.2004.10.003' if 'Mg' in f else '10.1016/j.scriptamat.2005.11.074'
 assert doi.lower()not in D06
 records.append(dict(source=origin,row=i,system=system,formula=f,secondary_mm=label,status=decision,candidate_primary=doi))
write('leads_checked.csv',records)
assert load('Li2006.json')['message']['alternative-id'][0]=='S1359646205008250'
assert load('Li2006.json')['message']['DOI']==records[-1]['candidate_primary']
assert load('xi05oa.json')['doi'].split('doi.org/')[1]==records[0]['candidate_primary']
write('reserve.csv',[dict(system='Cu-Mg-Sm',formula='Mg65Cu25Sm10',kind='exact',Dmm='5',url='https://doi.org/10.1016/j.intermet.2004.10.003',locator='pp. 638–640, Fig. 1 (Sm), Table 1 row Sm, Fig. 3b',note='В табл. 1 указан достигаемый максимум 5 мм. Рис. 1 подтверждает XRD при 5 мм. Указание Cu20 в одном месте методики даёт сумму 95. Формула Cu25 подтверждена таблицей, рисунками и текстом.',protocol='Xi2005_Cu_injection_XRD_DSC',asset='Xi2005_3.jpg',earlier_proxy='R11:1845|R21:251',Tg_K=418,Tx_K=470,Tm_K=711,Tl_K=723,thermal_rod_mm=1)])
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
for k in ['li06','xi05']:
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
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=sources[f]['url'].split('/')[-1],url=sources[f]['url'],sha256=sha(D/f),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()
add('Xi2005',[
 (1,638,'methods','X.K. Xi et al., Intermetallics 13, 638–641. Cu and individual 99.95 wt% rare-earth metals, then induction melting with Mg. Copper mold injection, cylinders 0.5–8 mm, XRD and DSC. One Cu20 typo in the nominal composition sentence, versus Cu25 in the abstract, introduction and Fig. 1 description.'),
 (2,639,'figure','Fig. 1: RE=Sm, 5 mm. Text confirms fully glassy rod. Fig. 2: DSC on 1 mm specimens. Sm absent from the abbreviated Fig. 1 caption but present in graph and text.'),
 (3,640,'table','Table 1, Sm row, Mg65Cu25RE10. Dc 5 mm. 1 mm thermal specimen, heating 20 K/min. Tg 418, Tx 470, ΔTx 52, Tm 711, Tl 723 K. Fig. 3b confirms 5 mm.'),
 (4,641,'text','Conclusions list Sm. The 11 substitutions change the rare-earth identity, not the ternary composition within Mg–Cu–Sm.')])
add('Mm2005',[(1,2291,'methods','§2, Mm is 45.1 at.% Ce, 33.6 La, 5.4 Pr, 15.9 Nd. Six elements in Mm–Co–Al.'),(2,2292,'figure','Fig. 4, 6–10 mm rods. Dc of 10, 5 and 3 mm refers to three mischmetal alloys.')])
add('Levit2006',[(1,2842,'methods','Gas jet flow electromagnetic levitation of 6 mm spheres, not rods.'),(2,2843,'figure','Fig. 2, x=0, Nd65Co25Al10. Diffraction shows crystalline peaks.')])
add('LiMT',[(1,1680,'text','Reference 5 is cited as a comparison of ternary Ln–Al–Co and mixed rare-earth alloy. New samples contain both La and Ce.'),(3,1682,'table','Table 1, (La0.5Ce0.5)65Al10(Co1−xCux)25 thermal data. No pure Pr or Nd row.'),(4,1683,'reference','Ref. 5: R. Li, S.J. Pang, H. Men, C.L. Ma and T. Zhang, Scripta Mater. 54 (2006), 1123–1126.')])
readings=['Samples A and B, rods 12 and 15 mm with XRD. No label for pure Pr or Nd.','Calorimetry for 15 mm rod center, outer edge and ribbon.','Distinct DSC labels Nd65Co25Al10, Pr65Co25Al10, La65Co25Al10, Ce65Co25Al10 and RE65Co25Al10. No critical diameters in the graph.','Compression curves for La, Ce and mixed RE. No pure Pr or Nd.','Fractography at two magnifications plus detail. No critical diameters.']
write('Li2006_figures.csv',[dict(doi='10.1016/j.scriptamat.2005.11.074',figure=n,url=sources[file]['url'],asset=file,reading=t)for n,(t,file)in enumerate(zip(readings,['Li2006_1.jpg','Li2006_gr2.gif','Li2006_gr3.gif','Li2006_gr4.gif','Li2006_5.jpg']),1)])
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'citations',len(cit),'PDF pages',len(blocks),'reserve',1)

