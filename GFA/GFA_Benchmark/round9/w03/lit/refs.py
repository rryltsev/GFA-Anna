"""Trace citations of Xia and Chen. Persist distinct citing DOIs including their registry."""
from round9.w03.lit.papers import *
import re,csv
from collections import defaultdict
def js(n):return json.loads((D/n).read_bytes())
def refs():
    index=defaultdict(dict)
    for i in (47,48):
        def row(s):
            key=(i,s.lower())
            if key not in index:index[key]=dict(queue=i,doi=s.lower(),S2=0,OC=0,title='',oa_url='')
            return index[key]
        for r in js(f's2_{i}.json')['citations']:
            s=(r.get('externalIds')or {}).get('DOI') or ''
            if not s:continue
            row(s).update(S2=1,title=r.get('title',''),oa_url=(r.get('openAccessPdf')or {}).get('url')or '')
        for r in js(f'oc{i}.json'):
            z=re.search('doi:([^ ]+)',r['citing'])
            if z:row(z.group(1)).update(OC=1)
    missing=[]
    for (i,s),r in index.items():
        if r['title']:continue
        name='oconly_'+s.lower().split('/')[-1].replace(':','_')+'.json'
        if not (D/name).exists():missing.append((name,'https://api.crossref.org/works/'+quote(s,safe='/')))
        else:r.update(title=js(name)['message']['title'][0])
    if missing:net.parallel(missing)
    with (D/'citations.csv').open('w',encoding='utf-8-sig',newline='') as o:
        w=csv.DictWriter(o,list(next(iter(index.values()))))
        w.writeheader();w.writerows(index.values())
    print('citations',len(index),'unlabeled',len(missing))
def second():
    doi={'feng':'10.1007/s11669-013-0222-5','apgd':'10.1063/1.4945407','gdrib':'10.1063/1.3072631','gdeffect':'10.1007/s11433-011-4363-4','fromcl':'10.1088/0022-3727/40/15/R01','cuag':'10.1016/j.msea.2005.11.073','xiamin':'10.1088/1742-6596/98/1/012015','gdacta':'10.1016/S1359-6454(01)00435-9'}
    q=[(s+'.json','https://api.crossref.org/works/'+quote(d,safe='/')) for s,d in doi.items()]
    q+=[('feng.html','https://link.springer.com/article/'+doi['feng']),('feng.pdf','https://link.springer.com/content/pdf/'+doi['feng']+'.pdf'),('xiamin.pdf','https://iopscience.iop.org/article/'+doi['xiamin']+'/pdf'),('apgd.pdf',js('s2_48.json')['citations'][6]['openAccessPdf']['url'])]
    net.parallel(q)
if __name__=='__main__':refs();second()
