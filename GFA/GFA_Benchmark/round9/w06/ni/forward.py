"""Local union of public citation lists on disk. No network."""
from pathlib import Path as P
import json, re, csv
from collections import defaultdict
def read(f):
    return json.loads(P(f).read_text(encoding='utf8'))
def savecsv(file,cols,rows):
    with P(file).open('w',encoding='utf8',newline='') as fout:
        w=csv.writer(fout)
        w.writerow(cols.split(','))
        w.writerows(rows)
def readmerge(targets,labels):
    src=defaultdict(set)
    title={}
    for k,d in targets.items():
        for source in ['oc','s2']:
            p=P(k+'_'+source+'.json')
            if not p.exists():continue
            q=read(p)
            if source=='oc':
                for n in q:
                    m=re.search(r'doi:(\S+)',n['citing'])
                    if m:src[m[1].lower()].add(k+'_OC')
            else:
                for n in q['citations']:
                    doi=(n['externalIds'] or {}).get('DOI')
                    if doi:
                        src[doi.lower()].add(k+'_S2')
                        title[doi.lower()]=n['title'] or ''
    ml=sorted(set(src)-set(title))
    P(labels+'missing.json').write_text(json.dumps(ml,indent=1),encoding='utf8')
    for i,d in enumerate(ml):
        f=P(labels+'title%03d.json'%i)
        if not f.is_file():f=P(labels+'reftitle%03d.json'%i)
        if not f.is_file():
            t=P(labels+'check%03d.json'%i)
            if t.exists():
                o=read(t)
                assert o['doi'].lower()=='https://doi.org/'+d
                title[d]=o['display_name']
            continue
        r=read(f)['message']
        assert r['DOI'].lower()==d
        title[d]=r.get('title',[''])[0]
    savecsv(labels+'forward.csv','doi,refs,title',[(d,' '.join(sorted(v)),' '.join(title.get(d,'').split())) for d,v in sorted(src.items())])
    print(labels,'DOIs',len(src),'OC',sum(any(w.endswith('_OC')for w in v)for v in src.values()),'S2',sum(any(w.endswith('_S2')for w in v)for v in src.values()), 'missing',len(set(src)-set(title)))
    return set(src)
if __name__=='__main__':
    a=readmerge(read("seeds.json"),'')
    b=readmerge(read('extra.json'),'ex')
    c=read('Kawa01s2.json')
    add=[[(q.get('externalIds') or {}).get('DOI','').lower(),q.get('title') or ''] for q in c['citations']]
    savecsv('kawacitations.csv','doi,title',add)
    print('Kawashima direct citations',len(add),'Union of DOI',len(a|b|{d for d,t in add if d}))
