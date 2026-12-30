"""Stage 15. The live queue is versioned before and after review. Freeze inputs, not the mutable parent queue."""
from pathlib import Path as P
from datetime import datetime, timezone
from urllib.parse import quote, unquote, urlencode, urlsplit, urljoin
import csv,json,sys,itertools,re,hashlib,collections,unicodedata,math
W=P('round9');D=W/'w15';V=W/'w14';B=W/'w13';L=P('literature_request');A=P('round7');R=P('round8');S=D/'meta'
def js(p):return json.loads(P(p).read_bytes())
def read(p):return P(p).read_text(encoding='utf-8-sig')
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def csvrows(p,sep=','):
 with P(p).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def save(file,h,z,rec,sep=','):
 if isinstance(h,str):h=h.split()
 file=D/file;data=[list(map(str,r))for r in [h,*z]]
 assert all(len(q)==len(h)for q in data)
 if rec:
    assert not file.exists(),file
    with file.open('w',encoding='utf-8-sig',newline='')as f:
        csv.writer(f,delimiter=sep).writerows(data)
 with file.open(encoding='utf-8-sig',newline='')as f:assert list(csv.reader(f,delimiter=sep))==data,file
def emit(path,v):
 assert not path.exists(),path
 path.parent.mkdir(parents=True,exist_ok=True)
 path.write_text(json.dumps(v,ensure_ascii=False,indent=1),encoding='utf8')
def snapshot(name):
 folder=D/name;assert not folder.exists()
 folder.mkdir(parents=True)
 sources=[*L.glob('*_09.*'),W/'queue.py']
 for f in sources:(folder/f.name).write_bytes(f.read_bytes())
 assert len(sources)==7
 return folder
def active(begin='start'):return csvrows(D/begin/'Очередь_09.csv',';')
def all_sources():
 x={i:d for i,d in enumerate(read(L/'DOI_первые_6.txt').splitlines(),1)}
 for r in active()+csvrows(D/'start/Получены_09.csv',';'):x[int(r['№'])]=r['DOI']
 assert sorted(x)==list(range(1,30))+list(range(47,112))and len(set(d.lower()for d in x.values()))==94
 return dict(sorted(x.items()))
def batches():
 d=all_sources();jobs={}
 for n in range(0,len(d),16):
    items=list(d.values())[n:n+16]
    jobs['cr%d.json'%n]='https://api.crossref.org/works?'+urlencode({'filter':','.join('doi:'+z for z in items),'rows':20,'select':'DOI,title,published,published-print,published-online,volume,issue,page,author,container-title,URL,link,type,alternative-id,license,relation'},safe='/:,')
    jobs['oa%d.json'%n]='https://api.openalex.org/works?'+urlencode({'filter':'doi:'+'|'.join(items),'per_page':25,'select':'id,doi,title,publication_year,locations,open_access,has_fulltext,referenced_works,ids,is_retracted'},safe='/:,')
 return jobs
if __name__=='__main__':
 if '--start'in sys.argv:
    folder=snapshot('start')
    paths=[*folder.glob('*'),V/'manifest.json',L/'DOI_первые_6.txt',L/'DOI_Dmax_H15.txt',L/'Очередь_08.csv',D/'base.py',R/'mining/excluded.txt',A/'sources/source.json',V/'Сверка_120.csv',V/'Ночной_резерв.csv',B/'pdf_unique.csv']
    assert sha(V/'manifest.json')=='7f7dae7034c27eb1670bf538bd1809fc9c77ecbe52bec941b3a732fa63fca6b0'
    emit(D/'start.json',dict(utc=datetime.now(timezone.utc).isoformat(),purpose='Audit of articles and independent chemistry before closing, including received PDFs and metadata. No admission via abstract count or text matching. No uploaded content sent for retrieval.',hashes={p.as_posix():sha(p) for p in paths}))
    emit(S/'batch1.json',batches())
 print('Baseline',len(active()),len(all_sources()),'including retrieved',len(all_sources())-len(active()))
 assert js(S/'batch1.json')==batches()
