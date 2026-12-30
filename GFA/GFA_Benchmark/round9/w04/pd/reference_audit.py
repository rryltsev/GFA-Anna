"""Audit of local patent and article lookup, not evidence of full-text access."""
from pdnet import *
import hashlib
def read(name):return json.loads(P(name).read_text('utf8'))
x={}
for f in sorted(P('.').glob('sweep??.json')):
    for item in read(f)['message']['items']:
        key=item['DOI'].lower()
        rec=x.setdefault(key,dict(doi=key,ttl=' '.join(item.get('title',[])),files=[]))
        rec['files'].append(f.name)
table('bibliography.csv','doi title search_files',[
 [k,t['ttl'],'|'.join(t['files'])] for k,t in sorted(x.items()) if pdpat.search(t['ttl']) or re.search(r'(?:Pd|Palladium)',t['ttl'])
])
print('Crossref rows,total DOI',sum(len(r['files']) for r in x.values()),len(x))
cr=read('Citing25CR.json')['message']
ss={item['externalIds']['DOI'].lower():item['title'] for item in read('zhangSemantic.json')['citations']}
oc={re.search(r'doi:(\S+)',item['citing'])[1].lower() for item in read('zhangCites.json')}
assert oc-set(ss)=={cr['DOI'].lower()}
print('Citing',len(oc),len(ss),len(oc|set(ss)))
table('zhang_citing.csv','doi title OpenCitations SemanticScholar',[
 [k,ss.get(k,cr['title'][0]),int(k in oc),int(k in ss)] for k in sorted(oc|set(ss))
])
r=[]
for f in sorted(P('.').glob('*.meta.json')):
    m=read(f)
    assert not m.get('sha256') or hashlib.sha256(P(m['name']).read_bytes()).hexdigest()==m['sha256']
    r.append([m['name'],m['source'],m.get('time'),m.get('status',''),m.get('size',''),m.get('sha256',''),m.get('error','')])
print('Saved, total requests',sum(1 for a in r if a[5]),len(r))
table('downloads.csv','name url utc http_status bytes sha256 error',r)
