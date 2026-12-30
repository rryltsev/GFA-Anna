from catalog import *
from urllib.parse import quote
import concurrent.futures
def get(it):
 f,url=it
 if (p/f).exists():return
 try:
  with urlopen(Request(url,headers={'User-Agent':'Alloy-Benchmark/1.0 bibliographic search'}),timeout=22) as r:a=r.read()
  j=json.loads(a)
  (p/f).write_bytes(a)
  print(f,len(a),flush=True)
 except Exception as e:print(f,str(e),flush=True)
 time.sleep(.5)
def more():
 d={}
 for i in [9,11,18,20,32,33,34]:
  n=json.loads((p/f'oa{i:02d}.json').read_text(encoding='utf8'))
  for j in range(2,(n['meta']['count']-1)//100+2):
   d[f'ex{i}_{j}.json']=n['source']+'&page='+str(j)
 for i,t in enumerate(['"critical diameter" metallic glass','"critical diameters" bulk glassy','"critical casting diameter" glass','"glass-forming ability" "binary" "minor" amorphous',
 'glass formation alloys "ternary" rare earth cobalt','bulk glasses "Zr" "oxygen" "binary" alloys','"ternary" "glass formation" bulk amorphous rod diameter','glass formation ability "critical size" glassy rod','"critical rod diameter" metallic',
 '"critical diameter" glass forming ability ternary alloy','"critical casting thickness" metallic glass ternary','"critical diameter" glass rare earth alloy',
 '"critical diameter" glass ability microalloying','bulk "critical diameter" glass formation addition','"bulk metallic" formation "Ni" "Ta" "P" ternary','"bulk metallic glass" "ternary" gallium','"bulk metallic glass" "ternary" "cobalt" addition',
 '"critical diameter" "metallic glass" "Hf" diameter','"bulk metallic glasses" "Ti" ternary "diameter"','"ternary" "bulk glassy alloys" critical']):
  d[f'ex{i+50}_1.json']='https://api.openalex.org/works?'+urlencode({'filter':'title_and_abstract.search:'+t,'per_page':100,'select':'id,doi,title,publication_year,open_access,abstract_inverted_index'})
 for i,doi in enumerate(['10.1016/j.actamat.2023.119386','10.1063/1.2183367','10.1063/5.0246669','10.1016/j.actamat.2023.119064','10.1016/j.jallcom.2007.06.076','10.1016/j.jallcom.2015.12.187']):
  d[f'cr{i}.json']='https://api.crossref.org/works/'+doi
 with ThreadPoolExecutor(3) as pool:list(pool.map(get,d.items()))
def combine():
 records={}
 for x in sorted(p.glob('ex*.json')):
  z=json.loads(x.read_text(encoding='utf8'))
  for u in z['results']:
   a=u['abstract_inverted_index'] or {}
   abstract=' '.join(w for i,w in sorted((j,w) for w,l in a.items() for j in l))
   records[u['id']]=[u['id'],u['doi'] or '',u['publication_year'],re.sub('<[^>]*>','',u['title'] or ''),u['open_access'].get('oa_url') or '',abstract]
 with (p/'catalog.csv').open(encoding='utf-8-sig') as f:old=list(csv.reader(f))
 for t in old[1:]:records.pop(t[0],None)
 with (p/'expanded.csv').open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerows(old);w.writerows(records.values())
 print('unique',len(records)+len(old)-1)
if __name__=='__main__':
 if '--fetch' in sys.argv:more()
 combine()
