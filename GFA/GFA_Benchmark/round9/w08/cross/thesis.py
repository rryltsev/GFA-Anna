"""Retrieve the publicly linked EPFL file. Check size and server checksum."""
from round9.w08.cross.material import *
from hashlib import md5
def source():
    root=load(D/'Tbundles.json')
    original,=[b for b in root['_embedded']['bundles']if b['name']=='ORIGINAL']
    m=D/'Tfiles.json'
    if not m.exists():get(m.name,original['_links']['bitstreams']['href'])
    paper,=[f for f in load(m)['_embedded']['bitstreams']if f['name'].lower().endswith('.pdf')]
    pub_url='https://infoscience.epfl.ch/bitstreams/'+paper['id']+'/download'
    assert pub_url in (D/'T7517.html').read_text(encoding='utf8')
    return paper,pub_url
def verify():
    paper,u=source()
    b=(D/'T7517.pdf').read_bytes()
    assert len(b)==paper['sizeBytes']and md5(b).hexdigest()==paper['checkSum']['value']
    return u
if __name__=='__main__':
    paper,u=source();print(paper['name'],paper['sizeBytes'],paper['checkSum'],u)
    from urllib.request import urlopen,Request
    from datetime import datetime,timezone
    from hashlib import sha256
    assert paper['sizeBytes']==23536630
    if not (D/'T7517.pdf').exists():
        for url in [u,paper['_links']['content']['href']]:
            rec=dict(name='T7517.pdf',url=url,utc=datetime.now(timezone.utc).isoformat())
            try:
                with urlopen(Request(url,headers={'User-Agent':'Alloy-Benchmark/1.0 (local academic reference check)'}),timeout=70)as h:
                    b=h.read(paper['sizeBytes']+1);assert b.startswith(b'%PDF-')
                    assert len(b)==paper['sizeBytes']and md5(b).hexdigest()==paper['checkSum']['value']
                    rec.update(status=h.status,size=len(b),sha256=sha256(b).hexdigest(),end=h.geturl().split('?')[0])
                (D/'T7517.pdf').write_bytes(b)
            except Exception as exc:rec['error']=repr(exc)[:180]
            with (D/'access.jsonl').open('a',encoding='utf8')as f:f.write(json.dumps(rec)+'\n')
            print(rec)
            if (D/'T7517.pdf').exists():break
    print(verify())
