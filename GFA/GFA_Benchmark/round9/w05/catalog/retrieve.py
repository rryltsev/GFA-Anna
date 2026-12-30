"""Download public metadata or data files, check publisher checksums. No third-party scripts run."""
from round9.w05.catalog.lookup import *
from urllib.request import urlopen,Request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from hashlib import sha256,md5
def read(n):return json.loads((D/n).read_bytes())
def sources():
    files={};z=read('zen.json')['files'][0]
    files['aourag.xlsx']=(z['links']['self'],z['size'],z['checksum'][4:])
    for f in D.glob('fs*.json'):
        for p in read(f.name)['files']:
            if p['id']not in (26709074,26709077,12978419,40536272,13010927,13010930):continue
            files[str(p['id'])+'_'+p['name']]=(p['download_url'],p['size'],p['computed_md5'])
    return files
def grab(item):
    name,(url,n,digest)=item
    if (D/name).exists():return
    info=dict(name=name,url=url,utc=datetime.now(timezone.utc).isoformat())
    try:
        with urlopen(Request(url,headers={'User-Agent':'GFA-benchmark/1.0'}),timeout=80)as res:
            p=res.read(50*1024**2)
            if digest:assert n==len(p) and md5(p).hexdigest()==digest,('checksum',len(p))
            if name.endswith('json'):json.loads(p)
            info.update(code=res.status,bytes=len(p),sha256=sha256(p).hexdigest())
        (D/name).write_bytes(p)
    except Exception as e:info.update(error=str(e)[:150])
    with (D/'public.jsonl').open('a',encoding='utf8')as g:g.write(json.dumps(info)+'\n')
    print(name,info.get('error',info.get('bytes')),flush=True)
def get(tasks):
    with ThreadPoolExecutor(max_workers=3)as t:list(t.map(grab,tasks.items()))
def run():
    f=sources()
    for i in (2,3):
        name,url=datacite(0,i);f[name]=(url,0,'')
    get(f)
if __name__=='__main__':run()
