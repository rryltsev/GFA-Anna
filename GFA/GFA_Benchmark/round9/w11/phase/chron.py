"""Read text-layer entries for Vol. 14(1973) Series 2 from the National Library's retrospective indexes.
Requests only the document header and OCR tail if HTTP ranges are available.
The extracted text is searched in RAM. No synthetic PDF saved. No modification of source scans.
"""
from util import *
import urllib.request,datetime,pymupdf as fitz,concurrent.futures,sys

urls=data('catalog_urls.json')
def get(k):
    n='issue'+str(k)+'.pdf'
    u=urls[n]
    try:
        req=urllib.request.Request(u,headers={'User-Agent':'ResearchDataAudit/1.0','Range':'bytes=-8500000'})
        with urllib.request.urlopen(req,timeout=85) as r:
            if r.status==206:
                first=int(r.headers['Content-Range'].split()[1].split('-')[0])
                body=r.read(8600000)
                sz=int(r.headers['Content-Range'].split('/')[-1])
                assert len(body)+first==sz
                q=urllib.request.Request(u,headers={'User-Agent':'ResearchDataAudit/1.0','Range':'bytes=0-849999'})
                with urllib.request.urlopen(q,timeout=45) as rr:
                    lead=rr.read(850000)
                b=lead+bytes(first-len(lead))+body
                source='range_of_index'
                sha256=hashlib.sha256(lead+body).hexdigest()
            else:
                b=r.read(130_000_000)
                assert len(b)<130_000_000 and b.startswith(b'%PDF-')
                source='full_index'
                sha256=hashlib.sha256(b).hexdigest()
        with fitz.open(stream=b,filetype='pdf') as doc:
            txt=[(i+1,p.get_text()) for i,p in enumerate(doc) if 15<=i<=80 or i>=len(doc)-29]
            found=[]
            for pg,t in txt:
                for row in t.split('\n'):
                    if re.search('Б[еe]рн[аa]рд|Куприн[аa]|Бурнаш[оeе]|14.{0,9}№.{0,2}[3з]|иридий|Ярмолюк|[Ии]ридия',row):found.append((k,pg,row.strip()[:115]))
            print(k,source,len(doc),sum(len(t) for _,t in txt),[x for x in found if re.search('Бернард|Куприна|Бурнаш[ое]|Ярмолюк|иридий',x[2])][:6],flush=True)
        log=[k,source,u,len(b),sha256,sum(len(t) for _,t in txt),len(found)]
        save('index'+str(k)+'.csv','issue PDFpage short_locator',found)
        with (d/'index_log.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(log)+'\n')
    except Exception as e:
        print(k,str(e)[:120],flush=True)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        list(pool.map(get,sys.argv[1:]))
