"""Publicly indexed scientific source PDFs, with a 180 MB transfer budget per document."""
import pathlib, urllib.request, json, hashlib, datetime, sys, concurrent.futures
from pathlib import Path
def get(item):
    n,url=item
    if '/' in n or '\\' in n or n.startswith('.') or not n.endswith('.pdf'):raise ValueError(n)
    if Path(n).exists():return
    rec=dict(path=n,url=url,time=datetime.datetime.now(datetime.timezone.utc).isoformat(),use='local research')
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'ResearchDataAudit/1.0'})
        with urllib.request.urlopen(req,timeout=65) as s:
            dat=s.read(180_000_000)
            if len(dat)>=180_000_000:raise ValueError('size limit')
            if not dat.startswith(b'%PDF'):raise ValueError('not a pdf')
            rec.update(status=s.status,size=len(dat),sha256=hashlib.sha256(dat).hexdigest(),content_type=s.headers.get('Content-type'),version=s.headers.get('Last-Modified'),final_url=s.url.split('?')[0])
            Path(n).write_bytes(dat)
    except Exception as e:rec['status']=str(e)
    return rec
with concurrent.futures.ThreadPoolExecutor(2) as pool:
    for rec in pool.map(get,json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig')).items()):
        if rec:
            print(rec['path'],rec['status'],rec.get('size'),flush=True)
            with open('download.jsonl','a',encoding='utf8') as f:f.write(json.dumps(rec)+'\n')
