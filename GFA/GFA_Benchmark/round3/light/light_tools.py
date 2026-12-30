"""Local acquisition and page review support, no upload."""
from pathlib import Path
import json,concurrent.futures,hashlib,urllib.request,re
from datetime import datetime,timezone
import pymupdf as fitz
P=Path
def get(item):
 name,url=item
 dest=P(name)
 log=P(name+'.meta.json')
 if dest.is_file() and log.is_file():return
 meta=dict(source=url,name=name,time=datetime.now(timezone.utc).isoformat(),use='local research only')
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/134.0.0.0 Safari/537.36'}),timeout=25) as res:
   body=res.read(60*1024*1024)
   if name.endswith('.pdf') and b'%PDF-' not in body[:1024]:raise ValueError('Non-PDF')
   meta.update(size=len(body),sha256=hashlib.sha256(body).hexdigest(),final=res.url.split('?')[0],status=res.status)
   if name.endswith('.pdf'):
    with fitz.open(stream=body,filetype='pdf') as d:meta['pages']=len(d)
   dest.write_bytes(body)
   print(name,len(body),meta.get('pages'),flush=True)
 except Exception as e:meta.update(error=str(e)[:240]);print(name,str(e)[:120],flush=True)
 log.write_text(json.dumps(meta,indent=1))
def batch(urls):
 with concurrent.futures.ThreadPoolExecutor(5) as p:list(p.map(get,urls.items()))
def show(name,pattern,limit=20):
 with fitz.open(name) as d:
  for i,p in enumerate(d):
   t=re.sub(r'\s+',' ',p.get_text())
   if re.search(pattern,t,re.I):print(i+1,'\n'.join(re.findall(r'.{0,40}(?:'+pattern+r').{0,110}',t,re.I)[:limit]))
def img(name,ns,scale=1.5):
 with fitz.open(name) as d:
  for n in ns:d[n-1].get_pixmap(matrix=fitz.Matrix(scale,scale)).save(name[:-4]+'_'+str(n)+'.png')
