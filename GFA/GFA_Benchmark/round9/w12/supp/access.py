"""Read publicly deposited metadata and article attachments identified by PII. Local checks before saving. 
Only known public endpoints. Denote each failed attempt explicitly."""
from pathlib import Path as P
import json,sys,csv,re
D=P('round9/w12/supp')
from round9.w07.eutectic import collect as c
from urllib.parse import quote,urlencode
from concurrent.futures import ThreadPoolExecutor
import time,threading,io,zipfile
from urllib.request import Request,urlopen
from datetime import datetime,timezone
def get(n,u):
    assert re.fullmatch(r'[A-Za-z0-9_.\-]{1,124}',n) and '..'not in n
    assert u.startswith(('https://ars.els-cdn.com/content/image/','https://api.crossref.org/works/','https://api.crossref.org/works?query.title=','https://www.osti.gov/','https://api.openalex.org/','https://api.figshare.com/','https://api.datacite.org/','https://ndownloader.figshare.com/','https://api.semanticscholar.org/','https://zenodo.org/','https://pmc.ncbi.nlm.nih.gov/','https://www.ebi.ac.uk/','https://europepmc.org/','https://pubs.rsc.org/','https://www.rsc.org/','https://link.springer.com/','https://static-content.springer-cdn.net/','https://www.researchsquare.com/','https://www.nature.com/','https://www.labxing.com/','https://www.chemistryviews.org/','https://repository.lib.ncsu.edu/','https://www.sciencedirect.com/','https://www.understandingglass.com/','https://www.crystallography.net/cod/','https://www.chem.msu.ru/','https://www.crystallography.net/archives/','https://users.encs.concordia.ca/','https://publications.polymtl.ca/','https://spectrum.library.concordia.ca/','https://pdfs.semanticscholar.org/','https://linkinghub.elsevier.com/','https://ntrs.nasa.gov/','https://royalsocietypublishing.org/','https://repository.tudelft.nl/','https://www.jstage.jst.go.jp/','https://www.mdpi.com/','https://mdpi-res.com/','https://www.materials.uoc.gr/','https://data.mendeley.com/','https://pmc.ncbi.nlm.nih.gov/','https://api.europepmc.org/','https://publications.rwth-aachen.de/','https://api.elsevier.com/','https://www.jmst.org/','https://pure.mpg.de/','https://api.openalex.org/','https://www.ams.org.cn/','https://t2r2.star.titech.ac.jp/','https://data.orchid-project.org/','https://files.sciengine.com/','https://cpl.iphy.ac.cn/','https://ouci.dntb.gov.ua/en/','https://old.imet.ac.ru/','https://dspace.unila.edu.br/','https://agh.rodbuk.pl/api/','https://pubs.aip.org/aip/','https://cdn.ncbi.nlm.nih.gov/pmc/blobs/','https://pmc-oa-opendata.s3.amazonaws.com/','https://api.github.com/repos/naha7789/GFA-predicting','https://raw.githubusercontent.com/aha079/GFA-predicting/master/','https://iopscience.iop.org/','https://iris.unito.it/retrieve/','https://ira.lib.polyu.edu.hk/bitstream/','https://api.github.com/repos/jaideep99/Atom-Classification','https://raw.githubusercontent.com/jaideep99/Atom-Classification/','https://figshare.com/','https://universaar.uni-saarland.de/','https://publikationen.sulb.uni-saarland.de/','https://publikationen.sulb.uni-saarland.de/handle/'))
    path=D/n
    if path.exists():return path
    log=dict(name=n,url=u,utc=datetime.now(timezone.utc).isoformat())
    try:
        with urlopen(Request(u,headers={'User-Agent':'Alloy-Benchmark/1.0 (academic reference check)'}),timeout=32)as a:
            b=a.read(46000000)
            assert 0<len(b)<46000000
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
    time.sleep(1.25)
    if path.exists():return path
def pool(fn,L,k=2):
    with ThreadPoolExecutor(k) as t:list(t.map(fn,L))
def file(x):
    name,pii,tail=x
    assert re.fullmatch(r'S[0-9X]{16}',pii)
    assert re.fullmatch(r'(mmc\d[.](pdf|docx|xlsx|doc|zip|xls|csv|txt)|gr\d{1,2}(_lrg)?[.](jpg|gif)|fx1[.]jpg)',tail)
    return get(name+'_'+tail,'https://ars.els-cdn.com/content/image/1-s2.0-'+pii+'-'+tail)

def fetch(item):return get(*item)
def inv(n,u):return n+'.json','https://api.crossref.org/works/'+quote(u,safe='()/')
if __name__=='__main__':
    if sys.argv[1]=='--extra':pool(fetch,list(zip(sys.argv[2::2],sys.argv[3::2])))
    if sys.argv[1]=='--ref':pool(fetch,[inv(n,u)for n,u in zip(sys.argv[2::2],sys.argv[3::2])])
    if sys.argv[1]=='--image':pool(file,[(sys.argv[2],sys.argv[3],p)for p in sys.argv[4:]])



