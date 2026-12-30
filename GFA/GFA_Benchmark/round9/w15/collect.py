"""Index existing open-access evidence. A resolver or record is not a full text."""
from .base import *
Z=D/'archive.md'
def old():
 t=read(Z);u=t[t.index('**30.'):t.index('## Эти файлы')]
 r={int(s[2:4]):(re.search(r'DOI \[([^\]]+)\]',s)[1],s.split('**')[1].split('. ',1)[1],s.splitlines()[1].strip())for s in u.split('\n\n')if s.startswith('**')}
 assert sorted(r)==list(range(30,47));return r
def scope():
 r=all_sources();r.update({k:v[0]for k,v in old().items()})
 assert len(r)==len(set(v.casefold()for v in r.values()))==111
 return dict(sorted(r.items()))
def many(a):return a if isinstance(a,list)else([]if not a else[a])
def doi(s):return re.sub('^https?://(dx[.])?doi[.]org/','',unquote(str(s)).lower()).strip()
def get_oa(x):
 if not isinstance(x,dict):return
 if isinstance(x.get('open_access'),dict)and x.get('doi'):
    oa=x.get('open_access',{});pdf=oa.get('oa_url')or''
    loc=many(x.get('locations',[]))
    paths=sorted({v for k in loc for v in (k.get('pdf_url'),k.get('landing_page_url')if k.get('is_oa') else'')if v})
    yield doi(x['doi']),'OpenAlex',oa.get('oa_status',''),x.get('id',''),[p for p in paths if p!=pdf]+([pdf]if pdf else[]),x
 if x.get('pid') and 'bestaccessright'in x:
    for id in many(x.get('pid')):
        if not isinstance(id,dict)or id.get('@classid')!='doi':continue
        paths=set()
        for item in many((x.get('children')or{}).get('instance')):
            for v in many(item.get('webresource')):
                for url in many(v.get('url')):
                    if url.get('$','').startswith(('https://','http://')):paths.add(url['$'])
        yield doi(id['$']),'OpenAIRE',x['bestaccessright'].get('@classid',''),' ',sorted(paths),x
def traverse(x):
 if isinstance(x,dict):
    if 'open_access'in x or 'bestaccessright'in x:
        yield from get_oa(x);return
    for k,v in x.items():
        if isinstance(v,(dict,list)):yield from traverse(v)
 elif isinstance(x,list):
    for v in x:yield from traverse(v)
def find():
 idx={v.lower().encode():n for n,v in scope().items()};rg=re.compile(b'|'.join(map(re.escape,idx)));files=[]
 for p in sorted(P('.').glob('**/*.json')):
    if D in p.parents or p.stat().st_size>6_000_000:continue
    s=p.read_bytes().lower()
    if not (b'oaf:entity'in s or b'openalex.org/w'in s):continue
    if not rg.search(s):continue
    files.append(p.as_posix())
 return files
def sources(extra=()):
 idx={v.lower():n for n,v in scope().items()}
 for f in [*js(D/'cached.json'),*extra]:
    for k,service,flag,ident,paths,x in traverse(js(f)):
        if k in idx:yield idx[k],service,flag,ident.strip(),paths,P(f).as_posix(),x
def tally(extra=()):
 a=collections.defaultdict(set)
 for n,db,status,ident,paths,f,x in sources(extra):a[n,db].add(status)
 for service in ('OpenAlex','OpenAIRE'):
    m=[(n,s)for(n,k),s in a.items()if k==service]
    print(service,len(m),collections.Counter('/'.join(sorted(v))for n,v in m))
 print('Neither',[n for n in scope()if(n,'OpenAIRE')not in a and(n,'OpenAlex')not in a])
 return a
def jobs():
 a=tally()
 batch=js(S/'batch1.json')
 r=scope()
 request={k:v for k,v in batch.items() if k.startswith('cr')and not(S/k).is_file()}
 base=batch['cr0.json'].split('?')[0]
 for j in [30,39]:
    items=[r[k]for k in range(j,min(j+9,47))]
    request[f'cr_hist{j}.json']=base+'?'+urlencode({'filter':','.join('doi:'+k for k in items),'rows':20,'select':'DOI,title,published,published-print,published-online,volume,issue,page,author,container-title,URL,link,type,alternative-id,license,relation'},safe='/:,')
 for n,doi in r.items():
    if (n,'OpenAIRE')not in a:request[f'op{n}.json']='https://api.openaire.eu/search/publications?doi='+quote(doi,safe='')+'&format=json'
 return request
if __name__=='__main__':
 if '--seed'in sys.argv:
    assert not Z.exists()
    Z.write_bytes((L/'Статьи_для_скачивания.md').read_bytes())
    emit(D/'cached.json',find());emit(S/'batch2.json',jobs())
    print('Complete records, including archive',len(scope()),'cached pages',len(js(D/'cached.json')),'new requests',len(js(S/'batch2.json')))
 else:tally(sorted(S.glob('op*.json')))
