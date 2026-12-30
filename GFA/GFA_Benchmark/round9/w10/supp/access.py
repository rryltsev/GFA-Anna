"""Read publicly deposited metadata and article attachments identified by PII. Local checks before saving. 
Only known public endpoints. Denote each failed attempt explicitly."""
from round9.w10.supp.local import *
from round9.w07.eutectic import collect as c
from urllib.parse import quote,urlencode
from concurrent.futures import ThreadPoolExecutor
import time,threading,io,zipfile
from urllib.request import Request,urlopen
from datetime import datetime,timezone
def get(n,u):
    assert re.fullmatch(r'[A-Za-z0-9_.\-]{1,124}',n) and '..'not in n
    assert u.startswith(('https://ars.els-cdn.com/content/image/','https://api.crossref.org/works/','https://www.osti.gov/','https://api.openalex.org/','https://api.figshare.com/','https://api.datacite.org/','https://ndownloader.figshare.com/','https://api.semanticscholar.org/','https://zenodo.org/','https://pmc.ncbi.nlm.nih.gov/','https://www.ebi.ac.uk/','https://europepmc.org/','https://pubs.rsc.org/','https://www.rsc.org/','https://link.springer.com/','https://static-content.springer-cdn.net/','https://www.researchsquare.com/','https://www.nature.com/','https://www.labxing.com/','https://www.chemistryviews.org/','https://repository.lib.ncsu.edu/','https://www.sciencedirect.com/','https://www.understandingglass.com/','https://www.crystallography.net/cod/','https://www.chem.msu.ru/','https://www.crystallography.net/archives/'))
    path=D/n
    if path.exists():return path
    log=dict(name=n,url=u,utc=datetime.now(timezone.utc).isoformat())
    try:
        with urlopen(Request(u,headers={'User-Agent':'Alloy-Benchmark/1.0 (academic reference check)'}),timeout=22)as a:
            b=a.read(25000000)
            assert 0<len(b)<25000000
            if n.endswith('.json'):json.loads(b)
            if n.endswith('.jpg'):assert b[:2]==b'\xff\xd8'
            if n.endswith('.gif'):assert b[:3]==b'GIF'
            if n.endswith('.cif'):assert b'_cell_length_a' in b
            if n.endswith('.pdf'):assert b'%PDF-'in b[:100]
            if n.endswith(('.docx','.xlsx','.zip')):assert zipfile.is_zipfile(io.BytesIO(b))
            if n.endswith('.doc'):assert b[:4]==b'\xd0\xcf\x11\xe0'
            if n.endswith('.xml'):assert b'<article' in b[:5000]
            log.update(status=a.status,size=len(b),sha256=c.sha256(b).hexdigest(),end=a.geturl().split('?')[0])
        path.write_bytes(b)
    except Exception as e:log['error']=repr(e)[:158]
    with c.lck:
        with (D/'access.jsonl').open('a',encoding='utf8')as out:out.write(json.dumps(log,ensure_ascii=False)+'\n')
        print(n,log.get('size',log.get('error','')),flush=True)
    time.sleep(1.05)
    if path.exists():return path
def pool(fn,L,k=2):
    with ThreadPoolExecutor(k) as t:list(t.map(fn,L))
def file(x):
    name,pii,tail=x
    assert re.fullmatch(r'S[0-9X]{16}',pii)
    assert re.fullmatch(r'(mmc\d[.](pdf|docx|xlsx|doc|zip)|gr\d{1,2}(_lrg)?[.](jpg|gif)|fx1[.]jpg)',tail)
    return get(name+'_'+tail,'https://ars.els-cdn.com/content/image/1-s2.0-'+pii+'-'+tail)
def supp(item):
    i,r,formats=item
    for ext in formats.split(','):
        if file((str(i),r['pii'],'mmc1.'+ext)):return
def ref(item):
    i,r=item
    return get('ref'+str(i)+'.json','https://api.crossref.org/works/'+quote(r['doi'],safe='/()'))
if __name__=='__main__':
    a=load('literature')
    if '--files'in sys.argv:
        ks=sys.argv[2].split(',');imgs=sys.argv[3].split(',')
        pool(file,[(n,a[int(n)]['pii'],j)for n in ks for j in imgs])
    if '--supp'in sys.argv:
        pool(supp,[(i,a[int(i)],sys.argv[3])for i in sys.argv[2].split(',')if a[int(i)]['tried']=='0'])
    if '--ref'in sys.argv:
        pool(ref,[(i,a[int(i)])for i in sys.argv[2].split(',')])
    if '--extra'in sys.argv:
        for n,u in zip(sys.argv[2::2],sys.argv[3::2]):get(n,u)

