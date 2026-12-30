"""Add DOCDB alternate publications and family-level citations, preserving R9 w07.
A linked number is not a new family. Only direct explicit evidence establishes an alias.
"""
from round9.w08.cross.fetch import D,rd,infos,load,digest,prop,text,P,sys,re,json
from round9.w07.eutectic.index import tags
from collections import defaultdict,Counter
import csv,io
def write(name,cols,rows):
    dst=D/(name+'.csv')
    stream=io.StringIO(newline='');w=csv.writer(stream);w.writerow(cols.split());w.writerows(rows)
    b=stream.getvalue().encode('utf-8-sig')
    if '--record'in sys.argv:
        assert not dst.exists()
        dst.write_bytes(b)
    assert dst.read_bytes()==b,name
def table(name):
    return list(csv.DictReader((D/(name+'.csv')).open(encoding='utf-8-sig',newline='')))
def build():
    path=D/'baseline.json'
    if '--freeze'in sys.argv:
        assert not path.exists()
        src=[P(t['path'])for t in rd('parents')]
        covered={v['publication']for v in rd('parents')}
        for p in sorted(P('round9/w07').rglob('*.html')):
            if b'itemprop="publicationNumber"'not in p.read_bytes()[:60000]:continue
            n=infos(p)[1]
            if n not in covered:src.append(p);covered.add(n)
        path.write_bytes(json.dumps({f.as_posix():digest(f)for f in src},indent=1).encode())
    base=load(path);old=rd('links');titles={v['publication']:v['title']for v in old}
    known={v['publication']for v in old if v['cached_or_related']=='1'}
    fs=defaultdict(set);own=defaultdict(set);refs=defaultdict(list);recs=[];met={};prior=[];numbers={};fseen=defaultdict(set)
    for i,(src,h)in enumerate(base.items()):
        p=P(src);assert digest(p)==h,p
        s,n,f,t=infos(p);f=f or '?'+n
        assert n not in met,(n,p)
        met[n]=(f,t);numbers[n]=src
        own[n].add(n);fs[n].add(f);fseen[f].add(n)
        for k,block in re.findall('<tr itemprop="([a-zA-Z]+)"[^>]*>(.*?)</tr>',s,re.S):
            if k=='appsClaimingPriority':
                prior.append([n,f,prop(block,'applicationNumber'),text(block)])
            if k not in ('docdbFamily','pubs','applications','countryStatus','parentApps','childApps','forwardReferencesFamily','backwardReferencesFamily'):continue
            g=prop(block,'publicationNumber')
            if not g:continue
            ti=prop(block,'title');org=prop(block,'assigneeOriginal')
            date=prop(block,'priorityDate');day=prop(block,'publicationDate')
            if k in ('docdbFamily','pubs','applications','countryStatus'):
                fs[g].add(f);own[g].add(n)
            else:
                refs[g].append((n,f,k,ti,org,date,day))
            recs.append([n,f,g,k,date,day,ti,org])
    write('extra_edges','pub family to relation priority published title assignee',recs)
    write('claims','pub family application label',prior)
    join=lambda a:'|'.join(sorted(set(a)-{''}))
    aliases=[]
    for n in sorted(fs):
        aliases.append([n,join(fs[n]),join(own[n]),int(n in met),int(n in titles),int(n in known),len(fs[n]),titles.get(n,met.get(n,['',''])[1])])
    write('aliases','pub family evidence local in_links old_associated nfamily title',aliases)
    more=[]
    for n,j in refs.items():
        title=Counter(u[3]for u in j if u[3]).most_common(1)
        v=title[0][0] if title else titles.get(n,'')
        tf=join(t[1]for t in j);c=join(t[4]for t in j);z=join(t[0]for t in j)
        more.append([n,int(n in titles),int(n in fs),tags(v),v,join(u[2]for u in j),len(set(t[1]for t in j)),tf,c,z])
    more.sort(key=lambda v:(v[2],v[1],-v[6],v[0]))
    write('linked','pub old_links covered tags title via source_families families assignees sources',more)
    prem=[]
    for k in [338,3006,1235,5061,5420,6100,2610,2637,2639,5212,5548,393,123,1573,1460]:
        r=old[k];n=r['publication']
        prem.append([k,n,r['title'],join(fs.get(n,set())),join(own.get(n,set())),join(t[2]for t in refs.get(n,[]))])
    write('leads','link_index pub title family covered_by additional_relation',prem)
    print('Parent files',len(base),'family keys',len(fseen),'alias union',len(aliases),'conflicts',sum(r[6]>1 for r in aliases))
    print('Earlier links now covered',sum(r[4]and not r[5]for r in aliases),'of 5605')
    print('New edges',dict(Counter(t[3]for t in recs)))
    print('Unique additional relation targets',len(more),'outside olds and aliases',sum(not z[1]and not z[2]for z in more))
if __name__=='__main__':build()
