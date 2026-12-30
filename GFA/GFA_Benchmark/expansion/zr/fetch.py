from pathlib import Path
import urllib.request,urllib.parse,sys,hashlib,datetime,json,concurrent.futures
def load(it):
    name,url=it
    if '/' in name or '\\' in name or name[0]=='.':
        raise ValueError(name)
    if Path(name).exists():return
    rec=dict(path=name,url=url,time=datetime.datetime.now(datetime.timezone.utc).isoformat(),use='local research only')
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ResearchDataAudit/1.0'}),timeout=22) as r:
            d=r.read(50_000_000)
            if len(d)==50_000_000:raise ValueError('size limit')
            rec.update(size=len(d),final_url=r.url.split('?')[0],sha256=hashlib.sha256(d).hexdigest(),status=r.status,content_type=r.headers.get('Content-type'),version=r.headers.get('Last-Modified'))
            Path(name).write_bytes(d)
    except Exception as e:
        rec['status']=str(e)
    return rec
with concurrent.futures.ThreadPoolExecutor(5) as pool:
    for r in pool.map(load,json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig')).items()):
        if r is not None:
            print(r['path'],r['status'],r.get('size'),flush=True)
            with open('download.jsonl','a',encoding='utf8') as f:f.write(json.dumps(r)+'\n')
