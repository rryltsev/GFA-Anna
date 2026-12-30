"""Public metadata and literature. No private data, uploads or authentication."""
from round9.w07.eutectic.index import *
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import time,threading
lck=threading.Lock()
def get(n,u):
    f=D/n
    if f.exists():return f
    info=dict(name=n,url=u,utc=datetime.now(timezone.utc).isoformat())
    try:
        with urlopen(Request(u,headers={'User-Agent':'Alloy-Benchmark/1.0 (local academic reference check)'}),timeout=21)as a:
            b=a.read(22500000);assert len(b)>50 and len(b)<22500000
            if n.endswith('.html')and 'patents.google.com' in u:assert b'itemprop="title"' in b
            if n.endswith('.json'):json.loads(b)
            if n.endswith('.jpg'):assert b[:2]==b'\xff\xd8'
            if n.endswith('.pdf'):assert b'%PDF-' in b[:80]
            info.update(status=a.status,size=len(b),sha256=sha256(b).hexdigest(),end=a.geturl().split('?')[0])
        f.write_bytes(b)
    except Exception as e:info['error']=repr(e)[:175]
    with lck:
        with (D/'access.jsonl').open('a',encoding='utf8')as out:out.write(json.dumps(info,ensure_ascii=False)+'\n')
        print(n,info.get('size',info.get('error','')),flush=True)
    time.sleep(.88)
    if f.exists():return f
def patent(no):
    assert re.fullmatch(r'[A-Z]{2}\d+[A-Z]\d?',no)
    return get(no+'.html','https://patents.google.com/patent/'+no+('/zh'if no.startswith('CN')else '/en'))
def pdf(no):
    s=infos(D/(no+'.html'))[0]
    m=re.search('href="(https://patentimages.storage.googleapis.com/[a-zA-Z0-9/.-]+.pdf)" itemprop="pdfLink"',s)
    if m and m[1].endswith(no+'.pdf'):return get(no+'.pdf',m[1])
def run():
    a=rd('links')
    v=[74,82,186,272,334,361,368,372,373,494,497,624,627,631,638,723,1230,1758,3224,4102,5418]
    names=[a[k]['publication']for k in v]+['US20100037990A1','JP2008095162A','JP2009509767A','US6695936B2']
    names=[s for s in names if s not in {k['publication']for k in rd('parents')}]
    with ThreadPoolExecutor(2)as pool:
        for v in pool.map(patent,names):pass
if __name__=='__main__':
    if '--pdf'in sys.argv:
        for n in sys.argv[2:]:pdf(n)
    elif '--other'in sys.argv:
        for n in sys.argv[2:]:patent(n)
    else:run()
