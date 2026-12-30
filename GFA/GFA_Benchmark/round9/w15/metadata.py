"""Edition-level bibliographic audit. Store internal locations and statuses separately from text availability."""
from .collect import *
import html
from difflib import SequenceMatcher
def clean(s):
 s=html.unescape(s)
 s=re.sub('<[^<>]+>','',s)
 return ' '.join(unicodedata.normalize('NFKC',s).replace('\u200b','').replace('\xa0',' ').split())
def alnum(s):
 return ''.join(c for c in unicodedata.normalize('NFKD',clean(s).casefold())if c.isalnum())
def details():
 listing={}
 for f in sorted(S.glob('cr*.json')):
    for t in js(f)['message']['items']:
        k=t['DOI'].lower();assert k not in listing
        listing[k]=(t,f.as_posix())
 assert set(listing)=={v.lower()for v in scope().values()}
 return {n:listing[k.lower()]for n,k in scope().items()}
def cited():
 d={int(t['№']):t['Статья']for t in active()}
 t=read(Z).splitlines()
 for i,s in enumerate(t):
    if m:=re.match(r'^\*\*(\d+)\.',s):
        n=int(m[1])
        if n not in d:d[n]=re.sub(r'\]\(https?://[^ ]+\)','',t[i+1]).replace('[','')
 assert set(d)==set(scope())
 return d
def main(record=False):
 paper=details();key=scope();existing=cited()
 status=collections.defaultdict(set);loaded=[];seen=set();ids=set();checks=[];full=[]
 all_input=set(js(D/'cached.json'))
 for n,service,flag,index,paths,f,x in sources(sorted(S.glob('op[0-9]*.json'))):
    ids.add((n,service));status[n,service].add(flag)
    if (n,service,flag,index,tuple(paths))in seen:continue
    seen.add((n,service,flag,index,tuple(paths)))
    loaded.append([n,key[n],service,flag,index,' | '.join(paths),f,sha(f)])
 assert sum(s=='OpenAIRE'for n,s in ids)==111
 for n,(x,locator)in paper.items():
    title=clean(' '.join(x['title']));v=existing[n];orig=alnum(v);nm=alnum(title)
    ok=nm in orig
    match=SequenceMatcher(None,nm,orig,autojunk=False)
    overlap=sum(t.size for t in match.get_matching_blocks())/len(nm)
    lead=x['author'][0];surname=lead.get('family',lead.get('name',''))
    journal=' '.join(x.get('container-title',[]))
    vol=x.get('volume','');pp=x.get('page','')
    years=sorted({x[f]['date-parts'][0][0]for f in ['published-print','published','published-online'] if f in x})
    printed=x.get('published-print',x['published'])['date-parts'][0][0]
    matchyear=any(str(y)in v for y in years)
    flags=[k for k,p in [('title',ok),('author',alnum(surname) in orig),('year',matchyear)]if not p]
    a,b=[','.join(sorted(status[n,service]))for service in ('OpenAIRE','OpenAlex')]
    if flags:checks.append([n,'|'.join(flags),'%.4f'%overlap,surname,printed,title,v])
    full.append([n,key[n],x['DOI'],title,surname,journal,vol,pp,printed,'|'.join(map(str,years)),'|'.join(x.get('alternative-id',[])),a,b,'|'.join(flags)or'exact',locator])
 save('access.csv','no doi service flag work urls source sha256',loaded,record)
 save('references.csv','no doi canonical title first journal volume pages year years alias OpenAIRE OpenAlex compare source',full,record)
 save('check_titles.csv','no flags overlap first year title listed',checks,record)
 print('DOI crosswalk',len(paper),'OpenAIRE',sum(k[1]=='OpenAIRE'for k in ids),'OpenAlex',sum(k[1]=='OpenAlex'for k in ids),'possible title/author/year exceptions',len(checks))
if __name__=='__main__':main('--record'in sys.argv)
