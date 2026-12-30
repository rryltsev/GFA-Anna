"""Retrieve public publisher and university pages cited in requested manifests. Run only for a new search, separate from offline checks."""
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.parse import urlsplit
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import hashlib,re,sys,json
D=Path(__file__).resolve().parent
def fetch(r):
 key,url=r['name'],r['url']
 assert re.fullmatch(r'[A-Za-z0-9_.-]+\.(json|html|pdf|jpg|gif|docx|xlsx|txt|xls|doc|csv|zip|xml)',key)
 assert url.startswith('https://')
 p=D/key
 if p.exists():return None
 meta=dict(**r,date=datetime.now(timezone.utc).isoformat())
 h={'User-Agent':'Mozilla/5.0'}
 if urlsplit(url).hostname=='pub.orcid.org': h['Accept']='application/json'
 if urlsplit(url).hostname=='api.openaire.eu': h['Accept']='application/json'
 if r.get('ref'):h['Referer']=r['ref']
 try:
  with urlopen(Request(url,headers=h),timeout=32)as f:b=f.read();meta['final_url']=f.geturl()
  if p.suffix=='.pdf':assert b.startswith(b'%PDF'),b[:27]
  if p.suffix=='.gif':assert b.startswith(b'GIF')
  if p.suffix=='.json':json.loads(b)
  if p.suffix=='.xml':assert b'OAI-PMH'in b
  if p.suffix in ('.docx','.xlsx','.zip'):assert b.startswith(b'PK')
  if p.suffix=='.html':assert b'html'in b.lower() or b'body'in b.lower()
  if p.suffix=='.jpg':assert b.startswith(b'\xff\xd8')
  meta.update(status='ok',size=len(b),sha256=hashlib.sha256(b).hexdigest())
  with p.open('xb')as out:out.write(b)
 except Exception as e:meta['status']=str(e)
 return meta
if __name__=='__main__':
 inp=json.loads((D/(sys.argv[1]+'.json')).read_text('utf8'))
 assert len({r['name']for r in inp})==len(inp)
 with ThreadPoolExecutor(max_workers=3)as pool,(D/'download.jsonl').open('a',encoding='utf8')as f:
  for r in pool.map(fetch,inp):
   if r:print(json.dumps(r,ensure_ascii=False),file=f,flush=True);print(r['name'],r['status'],r.get('size',''),flush=True)



