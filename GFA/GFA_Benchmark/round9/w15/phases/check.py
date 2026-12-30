"""Verify public source snapshots and article triage. Network-free. Run with python -B."""
from review import *
import pymupdf as pdf
from urllib.parse import parse_qs,urlparse
def source():
    out=[];dc=Counter()
    for file,url in data('paths.json'):
        p=D/file
        assert p.name==file and url.startswith('https://')
        size=p.stat().st_size if p.is_file() else None
        state='not_retrieved' if size is None else 'empty' if size==0 else 'file'
        if file=='base61.json':state='denied_address_omitted'
        if state=='file' and file.endswith('.json'):data(file)
        if file.startswith('IT'):state='certificate_expired'
        if file.startswith('AT'):state='http403'
        if file.startswith('ndl'):state='http503'
        if file=='Kuzma83.html':state='connection_timeout'
        if file in ('KuzmaRSL.html','Kuz90Ru.html'):state='dns_error'
        if file=='wco21GA.jpg':state='http404'
        out.append([file,url,state,size,sha(file) if p.is_file() else '']);dc[state]+=1
    save('sources.csv','file url status bytes sha256',out)
    print('URLs',len(out),dc)
def search():
    counts=Counter();num={};byid=defaultdict(list);titles={}
    for file,url in data('paths.json'):
        if 'opensearch/articles?title=' not in url:continue
        q=parse_qs(urlparse(url).query)['title'][0]
        d=data(file);num[q]=int(d['opensearch:totalResults'])
        assert counts[q]+1==int(d['opensearch:startIndex'])
        for r in d.get('items',[]):
            counts[q]+=1
            k=r['@id']
            byid[k].append(q)
            title=fmt(r['title'])
            paired=[x['@value'] for x in r.get('dc:identifier',[]) if x['@type']=='cir:DOI']
            titles[k]=[title,r.get('prism:publicationDate',''),'|'.join(paired),k]
    assert all(counts[q]==n for q,n in num.items())
    save('search_ja.csv','query count',[ [q,n] for q,n in num.items()])
    save('titles_ja.csv','title date doi url queries',[t+['|'.join(byid[k])] for k,t in titles.items()])
    print('CiNii title queries',len(num),'results',sum(num.values()),'unique records',len(titles))
    assert len([x for x in titles.values() if 'A metastable icosahedral quasicrystal' in x[0]])==2
def solution():
    phases=[(x['phase'],[float(x['x'+str(i)]) for i in [1,2,3]]) for x in rows('../../w13/phase_sites.csv') if x['system']=='Al-Co-Ho']
    phases.extend((x['formula'],[float(x[i]) for i in ['Al','Co','Ho']]) for x in rows('../../w05/phase/solid_solution.csv'))
    rows_j=rows('titles_ja.csv')
    probes=[('jp430_4','10.11316/jpsgaiyo.65.2.3.0_430_4','25pPSA-5 p.430 lower right',[.15,.2]),
            ('jp500_3','10.11316/jpsgaiyo.66.1.3.0_500_3','26aPS-71 p.500 lower left',[0,.15,.2]),
            ('jp405_4','10.11316/jpsgaiyo.66.2.3.0_405_4','21aPS-140 p.405 lower right',[0,.03,.06,.10,.15,.2])]
    out=[]
    for label,pid,locator,xs in probes:
        assert pid in [x['doi'] for x in rows_j]
        for x in xs:
            target=[2*x/3,2*(1-x)/3,1/3]
            dist,near=min((sum(abs(a-b) for a,b in zip(target,v)),f) for f,v in phases)
            new=dist>1e-8
            assert new==(x in (.03,.15))
            out.append(['Al-Co-Ho','Ho(Co1-xAlx)2',x,*target,int(new),near,round(100*dist,6),0,locator,label+'x.png',sha(label+'x.png'),'https://doi.org/'+pid])
    assert '0.15 and 0.20' in abstract('hoJP_o.json')
    save('samples.csv','system line x Al Co Ho new_vs_w05_w13 nearest L1_pp add_to_H15 locator asset sha256 url',out)
    print('Sample checks',len(out),'unique x',sorted({r[2] for r in out}),'additional interior only',sorted({r[2] for r in out if r[6]}))
def corroborate():
    t=data('../../w03/phase/denOpenAIRE.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
    u=data('../../w03/phase/kappaOpenAIRE.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
    for x in (t,u):assert x['bestaccessright']['@classid']=='CLOSED'
    assert '0-67' in t['description']['$'] and '.tau.6' in t['description']['$']
    h=fmt(abstract('Chin16_o.json'))
    assert 'Yb2Cu1.83Mg' in h and 'Yb9.034CuMg3.966' in h
    assert 'W3CoB3' in abstract('../../w13/maps/Jed_o.json')
    assert '1000°C' in abstract('../../w13/maps/Has_o.json')
    assert '0,02' in next(r['reason'] for r in rows('review.csv') if r['no']=='62')
    assert 'X-ray pure members' in (D/'agri62.html').read_text('utf8')
    ge=fmt((D/'Kuz90Ge.html').read_text('utf8'))
    assert all(s in ge for s in ('Кузьма','Чабан','Металлургия','1990','320','30458'))
    with pdf.open(D/'Kuzma24.pdf') as d:
        assert '116' in d[3].get_text() and 'Чепига' in d[7].get_text()
    with pdf.open(D/'DNB19.pdf') as d:
        assert 'Stegemann, Frank' in d[34].get_text()
    assert len(rows('review.csv'))==7
    assert set(r['no'] for r in rows('holdings.csv'))==set(str(i) for i in P)
    assert sum(r['access']=='reading_room_only' for r in rows('holdings.csv'))==1
    assert len(rows('citations.csv'))==162 and len(rows('title_index.csv'))==146
    for f in ('holdings.csv','serials.csv','samples.csv','citations.csv'):
        for r in rows(f):assert sha(r.get('asset',r.get('source')))==r['sha256']
    print('Local article checks OK')
def manifest():
    if (D/'notes.md').is_file():
        text=(D/'notes.md').read_text('utf-8')
        for x in re.findall(r'\]\(([^)]*)\)',text):
            if not x.startswith('https://'):assert (D/x.split('#')[0]).is_file(),x
    files=sorted(p for p in D.iterdir() if p.is_file() and p.name!='manifest.csv')
    save('manifest.csv','file bytes sha256',[[p.name,p.stat().st_size,sha(p)] for p in files])
    print('Manifest',len(files))
if __name__=='__main__':
    source();search();solution();corroborate();manifest()
