"""Download public research papers or bibliographic data only. Offline validators never call fetch()."""
from pathlib import Path
import urllib.request,urllib.parse,datetime,hashlib,json,re,sys,time
from concurrent.futures import ThreadPoolExecutor
A=Path(__file__).resolve().parent/'meta'
def retrieve(item):
    name,url=item
    assert re.fullmatch(r'[a-zA-Z0-9_]+[.](?:pdf|jpg|json|html|xml|png|dat|txt|csv|zip|xlsx)',name)and url.startswith('https://')
    p=A/name
    if p.exists():return
    meta={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'url':url,'name':name}
    request=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/136.0 Safari/537.36'})
    try:
        time.sleep(.55)
        with urllib.request.urlopen(request,timeout=25)as f:
            data=f.read(65000000)
            meta.update(status=f.status,mime=f.headers.get('Content-Type'),redirect=urllib.parse.urlsplit(f.geturl()).netloc)
        assert 0<len(data)<65000000
        if name.endswith('.pdf'):assert b'%PDF-'in data[:320],'not pdf'
        if name.endswith(('.xlsx','.zip')):assert data[:2]==b'PK','not archive'
        if name.endswith('.json'):json.loads(data)
        if name.endswith('.jpg'):assert data[:2]==b'\xff\xd8'
        if name.endswith('.png'):assert data[1:4]==b'PNG'
        p.write_bytes(data)
        meta.update(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    except Exception as e:meta['error']=str(e)[:140]or type(e).__name__
    return meta
if __name__=='__main__':
    assert not(A.parent/'manifest.json').exists()
    name=sys.argv[1];assert re.fullmatch('batch[0-9]+',name)
    with ThreadPoolExecutor(max_workers=2)as pool:
        for row in pool.map(retrieve,json.loads((A/(name+'.json')).read_bytes()).items()):
            if row:
                with (A/'access.jsonl').open('a',encoding='utf-8')as f:f.write(json.dumps(row,ensure_ascii=False)+'\n')
                print(row['name'],row.get('bytes',row.get('error')),flush=True)


