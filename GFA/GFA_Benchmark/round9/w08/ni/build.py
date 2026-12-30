"""Build offline source index, citation graph and sample crosscheck."""
from pathlib import Path
import runpy
D=Path(__file__).resolve().parent
globals().update({k:v for k,v in runpy.run_path(str(D/'reserve.py')).items() if not k.startswith('__')})

def load(f):
 f=D/(f+'.json')
 if f.is_file():return json.loads(f.read_text(encoding='utf8'))
 return {}
def authors(d):return [x['author']['display_name']for x in d.get('authorships',[])]

seed={"Yuan":"10.3724/SP.J.1037.2011.00074","Meng":"10.1016/j.jnoncrysol.2011.01.020","Fei":"10.1016/j.actamat.2025.121206","AgNi":"10.1016/j.jnoncrysol.2011.07.015","Splat":"10.1016/0022-3093(93)90154-P","YTa":"10.1007/s12666-011-0059-8","YZr":"10.1016/j.intermet.2010.01.023","YHf":"10.1360/132012-289","YCl":"10.1016/j.actamat.2011.05.065","YtaX":"10.4028/www.scientific.net/MSF.561-565.1421","YDual":"10.1016/j.matdes.2019.108142","YAg":"10.7566/JPSJ.82.124603","YCo":"10.1007/s40843-023-2510-5","YAgCu":"10.1016/j.actamat.2012.12.031"}
seed.update({"NiWB":"10.1016/j.jallcom.2019.151661","NiT":"10.1016/j.scriptamat.2010.03.044","NiNb":"10.1016/j.intermet.2006.12.008","NiNFe":"10.1016/j.intermet.2017.06.012","AgNiNb":"10.1007/s40195-018-0756-y","NbNi2":"10.1016/j.jallcom.2007.02.050","NWb2":"10.1016/j.jnoncrysol.2022.121679"})
titles={};sup={};journal={};seen={}
def push(title,doi,c,k=''):
 if doi:doi=doi.lower().replace('https://doi.org/','').strip('.')
 else:doi='s2:'+str(k)
 if title:titles[doi]=title
 if c:sup.setdefault(doi,set()).add(c)
def ocdoi(s):
 x=re.findall(r'doi:([^ ]+)',s,re.I)
 return x[0]if x else ''
def fromss(r,c):
 if r:push(r.get('title',''),(r.get('externalIds')or{}).get('DOI',''),c,r.get('paperId'))
for k in seed:
 for v in load("citing"+k).get('data',[]):fromss(v['citingPaper'],k+'.s2')
 for v in load("oc"+k):
  if (id:=ocdoi(v['citing'])):push('',id,k+'.oc')
for k in seed:
 for v in load("ocr"+k):
  if (id:=ocdoi(v['cited'])):push('',id,k+'.ref')
for f in sorted(D.glob('author*.json')):
 for v in load(f.stem).get('data',[]):fromss(v,'author.'+f.stem[6:])
for f in ['round9/w06/ni/forward.csv','round9/w06/ni/exforward.csv','round9/w03/transition/citing.csv','round9/w06/minor/index.csv']:
 for v in read(f):
  doi=v.get('doi',v.get('citing_doi','')).lower()
  if doi in sup:
   seen.setdefault(doi,set()).add(f)
   if doi not in titles and v.get('title'):titles[doi]=v['title']

for p in sorted(D.glob('*ref_*.json')):
 v=load(p.stem).get('message',{})
 d=v['DOI'].lower()
 if d in sup and v.get('title'):titles[d]=v['title'][0]

def label(s):return s.replace("Fei","Howard")
def count(kind):return len([1 for d in sup if any(z.endswith(kind)for z in sup[d])])
def cnt(k,m):return len([1 for d in sup if any(z in sup[d] for z in (k+'.'+x for x in m))])
seeds=[]
for k,d in seed.items():
 seeds.append(dict(id=label(k),doi=d,prefix=k,forward=cnt(k,['oc','s2']),OC=cnt(k,['oc']),S2=cnt(k,['s2']),OC_biblio=cnt(k,['ref']),files='|'.join(f.name for x in ['oc','ocr','citing']if(f:=D/(x+k+'.json')).is_file())))
write('seeds.csv',seeds)
graph=[]
for d,src in sorted(sup.items()):
 url='https://www.semanticscholar.org/paper/'+d[3:] if d.startswith('s2:')else 'https://doi.org/'+d
 graph.append(dict(key=d,url=url,title=titles[d],provenance='|'.join(sorted(map(label,src))),already_indexed='|'.join(sorted(seen.get(d,[])))))
write('graph.csv',graph)
assert len(seed)==21 and len(graph)==len(titles)==770 and len(seen)==250
queries=[];sources={};dl=[]
for p in sorted(D.glob('*.jsonl')):
 if p.stem=='blocks':continue
 for i,line in enumerate(p.read_text('utf8').splitlines()):
  r=json.loads(line)
  if p.stem=='download':
   if r.get('sha256'):
    assert r['sha256']==sha(D/r['name'])
    sources[r['name']]=r
   dl.append({k:r.get(k,'')for k in 'name url final_url date size sha256 status'.split()})
  else:
   queries.append(dict(topic=p.stem,query_zero_based=i,query=r['q'],hits=json.dumps(r['results'],ensure_ascii=False)))
write('queries.csv',queries)
write('sources.csv',dl)
from xml.etree import ElementTree as ET
from zipfile import ZipFile
with ZipFile(D/'HowSI.docx')as f:
 root=ET.fromstring(f.read('word/document.xml'))
 t=[''.join(x.text or ''for x in v.findall('.//{*}t'))for v in root.findall('.//{*}p')]
 assert len([s for s in t if s.startswith('Figure S')])==6 and 'Ta37.4Ni39.9Co22.7'in ''.join(t)
blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf'
 src=Path(data.get(key,D/f))
 url=links[key] if key in links else sources[f]['url']
 z=pm.open(src)
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=src.name,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=src.name,original=url.split('/')[-1],url=url,sha256=sha(src),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()


add('TaB',[(4,4,'text','§0014 допускает от 50 об.% аморфной фазы.'),(5,5,'text','№1, всасывание расплава в водоохлаждаемую медную форму. 2 мм, длина 5 см.'),(6,6,'table','Таблица 1, диаметр образца, №4–12 тройные, №13 и далее многокомпонентные. См. Meng_crosscheck.csv.'),(7,7,'table','Продолжение таблицы. До №31 включительно многокомпонентные сплавы.'),(8,8,'figure','Рис. 1, нижняя кривая для первого примера. Индивидуальных кривых №4–12 нет.')])
add('TaA',[(6,6,'table','Предшествующая публикация той же патентной семьи. Повторно не учитывать.')])
add('TaM',[(3,1788,'table','Рис. 1, 2 и табл. 1. Только три тройных состава сопоставлены при 2 мм. Термоданные в Meng_crosscheck.csv.')])
add('CN1982495A',[(7,7,'table','№25 и №26. Диаметр образцов 2 мм.')])
add('Hitit15',[(7,168,'text','§4. 100 мкм для Ni51W31.6B17.4 характеризует толщину.')])
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))

js('audit.json',dict(mask=len(initial),prior_expanded=len(mask),queries=len(queries),successful_assets=len(sources),attempts=len(dl),seeds=len(seed),distinct_keys=len(graph),doi_keys=sum(not r['key'].startswith('s2:')for r in graph),earlier_keys=len(seen),forward=sum(any(z.endswith(('.s2','.oc'))for z in s)for s in sup.values()),backward=count('.ref'),author_keys=sum(any(z.startswith('author.')for z in s)for s in sup.values()),sample=len(res),critical=0,eligible=0))
print((D/'audit.json').read_text())

