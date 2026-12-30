"""Offline provenance union and title-only screen of three independent indexes."""
from round9.w08.cross.index import *
from round9.w08.cross.thesis import verify
from round9.w08.cross.material import titles
import html
def main():
    logs=[json.loads(x)for x in (D/'access.jsonl').read_text(encoding='utf8').splitlines()]
    assert len(logs)==113
    files=[v for v in logs if v.get('sha256')]
    assert len(files)==len(set(x['name']for x in files))==73
    for z in files:assert digest(D/z['name'])==z['sha256'],z['name']
    assert (D/'Tfiles.json').exists()
    verify()
    seen=defaultdict(set);labels=defaultdict(list);counts=Counter()
    def add(name,doi,label=''):
        if not doi:return
        doi=doi.lower().strip()
        if not doi.startswith('10.'):return
        if label:labels[doi].append(' '.join(html.unescape(re.sub('<[^>]*>','',label)).split()))
        seen[doi].add(name);counts[name]+=1
    for pref,N in [('t',5),('pt',4),('si',4)]:
        for i in range(N):
            k=pref+str(i)
            for v in load(D/(k+'.json'))['message']['items']:
                add(k,v['DOI'],(v.get('title')or [''])[0])
    print('Crossref results',sum(counts.values()),'identifiers',len(seen))
    for k in ['se0','se5','se9','ss']:
        o=load(D/(k+'.json'))
        for key in ['references','citations']:
            for a in o[key]or []:add(k+'_'+key,(a.get('externalIds')or {}).get('DOI'),a.get('title')or '')
    print('With Semantic Scholar',sum(counts.values()),len(seen))
    for k in ['oc','oc0','oc2','oc5','oc9']:
        for d in load(D/(k+'.json')):
            for x in re.findall(r'doi:(\S+)',d['citing']):add(k,x)
    print('With OpenCitations',sum(counts.values()),len(seen))
    for i,doi in enumerate(titles()):
        a=load(D/f'key{i}.json')['message'];assert doi.lower()==a['DOI'].lower()
        add('key'+str(i),doi,a['title'][0])
        for p in a.get('reference',[]):add('key'+str(i)+'_refs',p.get('DOI'),p.get('article-title')or '')
    rows=[]
    for d,v in sorted(seen.items()):
        t=max(labels.get(d,['']),key=len)
        metal=bool(re.search(r'glass|amorph|vitrif',t,re.I))
        rare=bool(re.search(r'platinum|palladium|precious|jewell?ery|(?<![a-z])(?:Pt|Pd)(?![a-z])|[A-Z][a-z]?(?:Pt|Pd)',t))
        bulk=bool(re.search(r'bulk|critical (?:casting )?(?:diameter|thickness)|glass.?form|ternary',t,re.I))
        tid=bool(re.search(r'ternary|critical (?:casting )?(?:diameter|thickness)|cast(?:ing|able) diameter',t,re.I))
        rows.append([d,'|'.join(sorted(v)),t,int(metal),int(rare),int(bulk),int(tid),int(metal and bulk and (rare or tid))])
    write('papers','doi records title glass precious bulk ternary_or_D screen',rows)
    print('With Crossref references',sum(counts.values()),'DOI',len(rows),'titled',sum(bool(r[2])for r in rows),'in screen',sum(r[-1]for r in rows))
    write('sizes','file entries_with_doi distinct_doi',[[k,v,sum(k in x for x in seen.values())]for k,v in sorted(counts.items())])
    print('Search pages',len(load(D/'web.json')))
if __name__=='__main__':main()
