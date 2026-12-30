"""Citation union from public exports. No network or paper upload."""
from pathlib import Path as P
import csv, re, json, hashlib

def dump(name, header, rows):
    with open(name,'w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)
def read(p):
    return json.loads(P(p).read_text('utf8'))

sources=[]
for p in sorted(P('.').glob('*.meta.json')):
    m=read(p)
    f=P(m['name'])
    h=m.get('sha256','')
    if h:
        assert f.exists() and hashlib.sha256(f.read_bytes()).hexdigest()==h
    sources.append([f.name,m['source'],m.get('time',''),m.get('size',''),m.get('status',''),m.get('error',''),h])
dump('downloads.csv','file url utc bytes http error sha256',sources)
print('downloaded/status',sum(1 for r in sources if r[-1]),len(sources))
cross={}
for f in [P('Lu13CR.json'),P('JSRef6json'),*P('.').glob('*Ref*.json')]:
    if '.meta.' in f.name:continue
    z=read(f)['message']
    cross[z['DOI'].lower()]=z['title'][0]
a=[]
for k,work in [('ZN','07'),('JS','10'),('YA','Yuan')]:
    ss={r['externalIds']['DOI'].lower():r['title'] for r in read(k+'semantic.json')['citations']}
    oc={re.search(r'doi:(\S+)',r['citing'])[1].lower() for r in read(k+'oc.json')}
    for doi in sorted(oc|set(ss)):
        a.append([work,doi,cross.get(doi) or ss[doi],int(doi in oc),int(doi in ss)])
    print(k, len(oc),len(ss),len(oc|set(ss)))
dump('citing.csv','work citing_doi title OpenCitations SemanticScholar',a)
