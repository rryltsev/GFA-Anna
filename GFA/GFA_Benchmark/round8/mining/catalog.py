"""Public bibliographic metadata only. Reuse successful responses. No private data sent."""
from urllib.parse import urlencode
from urllib.request import Request,urlopen
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,time,re,csv,sys
p=Path(__file__).resolve().parent
queries=[
 'ternary bulk metallic glass','ternary bulk glassy','ternary bulk amorphous','ternary metallic glasses glass forming ability',
 'ternary bulk glass formation','ternary glass forming ability critical diameter','ternary bulk glass','ternary bulk metallic alloy',
 'Cu Zr glass forming ability minor addition','Ni Nb glass forming ability','zirconium sulfur metallic glass','Cu Zr glass forming ability addition',
 'ternary glassy alloy','Ni Nb bulk metallic glass addition','new ternary bulk amorphous alloys','bulk metallic glasses microalloying CuZr','ternary amorphous rods',
 'high glass forming ability Ni Ta','ternary bulk metallic glasses system',
 'metallic glasses microalloying','ternary metallic glass diameter','bulk metallic glass composition dependence glass forming ability',
 'bulk metallic glasses Ti Be ternary','critical diameter metallic glasses','bulk metallic glass gallium alloys',
 'glass forming ability CuHf','glass forming ability NiTa','glass forming ability CuZr','glass forming ability NiNb','glass forming ability binary alloys addition',
 'Zr Ni bulk metallic glass ternary','Ti Ni ternary bulk metallic glass','glass forming ability ternary Zr','glass forming ability ternary alloys BMG',
 'ternary glass-forming alloys composition','ternary bulk amorphous','glass forming ability ternary Ni',
 'nonmetal ternary bulk metallic glass','ternary alloys glass-forming ability Rare Earth','metallic glasses oxygen glass forming ability binary',
 'Zr Cu bulk metallic glass sulfur','ternary bulk amorphous rare earth','glass forming ability bulk metallic glasses ternary substitution',
 '三元 块体 非晶合金 玻璃形成能力 临界直径','三元 大块非晶合金','块体 非晶合金 临界直径',
 'ternary metallic glass lanthanide','ternary metallic glasses machinability', 'binary alloy minor alloying glass forming ability',
 'ternary metallic glass phase diagram rod bulk'
]
def run(it):
 i,t=it
 dest=p/f'oa{i:02d}.json'
 if dest.exists():return
 flt='title.search:' if i in [0,1,2,3,4,6,7,12,16,19,21,23,24,25,26,27,28,29,35,36,43,44,45] else 'title_and_abstract.search:'
 url='https://api.openalex.org/works?'+urlencode({'filter':flt+t,'per_page':100,'select':'id,doi,title,publication_year,open_access,abstract_inverted_index'})
 for attempt in range(2):
  try:
   with urlopen(Request(url,headers={'User-Agent':'Alloy-Benchmark/1.0 (bibliographic search, local analysis)'}),timeout=18) as f:a=json.load(f)
   dest.write_text(json.dumps({'filter':flt+t,'source':url,'meta':a['meta'],'results':a['results']},ensure_ascii=False),encoding='utf8')
   print(i,len(a['results']),flush=True)
   time.sleep(.6);return
  except Exception as e:
   if attempt==1:print(i,t,str(e),flush=True)
   time.sleep(1.5)
def join():
 records={}
 for x in sorted(p.glob('oa??.json')):
  z=json.loads(x.read_text(encoding='utf8'))
  for u in z['results']:
   a=u['abstract_inverted_index'] or {}
   abstract=' '.join(w for i,w in sorted((j,w) for w,l in a.items() for j in l))
   records[u['id']]=[u['id'],u['doi'] or '',u['publication_year'],re.sub('<[^>]*>','',u['title'] or ''),u['open_access'].get('oa_url') or '',abstract]
 with (p/'catalog.csv').open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerow(['id','doi','year','title','oa','abstract']);w.writerows(records.values())
 print('unique',len(records))
if __name__=='__main__':
 if '--fetch' in sys.argv:
  with ThreadPoolExecutor(3) as pool:list(pool.map(run,enumerate(queries)))
 join()
