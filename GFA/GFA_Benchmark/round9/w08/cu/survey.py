"""Map references/citations locally, no internet needed after metadata capture."""
from pathlib import Path as P
from collections import defaultdict,Counter
import csv,json,re
BASE=P('../../..')
def read(p):return json.loads(P(p).read_text(encoding='utf-8-sig'))
def rows(p,delimiter=','):
    with P(p).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f,delimiter=delimiter))
def save(p,keys,rr):
    with P(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(keys.split(','));w.writerows(rr)
def norm(s):
    return re.sub('^(?:https?://(?:dx[.])?doi.org/|doi: *)','',(s or '').strip().lower())
def key(s):
    return re.sub('[^a-z0-9]+','',s.lower())
def present(s):
    return bool(re.search(r'(?:cu|copper).*(?:zr|hf|zirconi|hafni)|(?:zr|hf|zirconi|hafni).*(?:cu|copper)',s,re.I))
def metal(s):
    return bool(re.search(r'metallic|bulk|glass[- ]?form|BMG|amorph|alloy|glassy|metal glass|metallic glasses|metallic glass|金属玻璃|非晶',s,re.I))
def analysis():
    idx=rows('../../w06/minor/index.csv');assert len(idx)==10274
    mask=set((BASE/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines());assert len(mask)==762
    recent=rows('../../w06/cu/title_screen.csv')
    earlier={'w06 Cu/Zr':recent,'w06 minor':idx,'w03 #47':[r for r in rows('../../w03/lit/citations.csv') if r['queue']=='47'],'w03 #10':[r for r in rows('../../w03/transition/citing.csv') if r['work']=='10']}
    old=defaultdict(set); known={}
    for k,records in earlier.items():
        for r in records:
            d=norm(r.get('doi') or r.get('citing_doi'))
            if d:old[d].add(k);known[d]=r['title']
    # Avoid folding subsequent waves into the reference set on replay.
    def belongs_to_prior_wave(p):
        if p.name=='Журнал.md':return False
        for part in p.parts:
            if re.fullmatch(r'w\d+',part) and int(part[1:])>=8:return False
            if re.fullmatch(r'round\d+',part) and int(part[5:])>=10:return False
        return True
    notes={p.relative_to(BASE).as_posix():p.read_text(encoding='utf-8-sig',errors='ignore').lower() for pat in ['expansion/**/*.md','round*/**/*.md','literature_request/*.md'] for p in BASE.glob(pat) if belongs_to_prior_wave(p)}
    def mentioned(d):return '|'.join(k for k,v in notes.items() if d and d in v)
    links=defaultdict(set);titles={};noid=[];id2sources=defaultdict(set);years={}
    extra={k:read(k+'_CR.json')['message']['DOI'] for k in ['TaWu','SeNb','ZrRh']}
    for k,d in {**read('seeds.json'),**extra}.items():
        for typ in ['_s2','_oc','_cr','_oa','_ocr']:
            fn=P(k+(typ.upper() if k in extra else typ)+'.json')
            if not fn.exists():continue
            a=read(fn)
            if typ=='_s2':
                for way,group in [('citing','citations'),('ref','references')]:
                    for r in a.get(group) or []:
                        ds=norm((r.get('externalIds') or {}).get('DOI'))
                        if not ds:noid.append([k,way,'S2',r['paperId'],r['title']]);continue
                        links[ds].add((k,way,'S2'));titles[ds]=r['title'] or '';years[ds]=r.get('year') or ''
            if typ=='_oc':
                for r in a:
                    m=re.search('doi:(\\S+)',r['citing'])
                    if m:links[norm(m[1])].add((k,'citing','OC'))
            if typ=='_ocr':
                for r in a:
                    m=re.search('doi:(\\S+)',r['cited'])
                    if m:links[norm(m[1])].add((k,'ref','OC'))
            if typ=='_cr':
                for r in a['message'].get('reference',[]):
                    ds=norm(r.get('DOI'))
                    if not ds:noid.append([k,'ref','CR',r.get('key'),r.get('article-title') or r.get('unstructured') or '']);continue
                    links[ds].add((k,'ref','CR'))
                    if r.get('article-title'):titles[ds]=r['article-title']
                    if r.get('year'):years[ds]=r['year']
            if typ=='_oa':
                for oid in a.get('referenced_works',[]):id2sources[oid.rsplit('/',1)[-1]].add(k)
    for kk,ss in [('w03 #47','S47'),('w03 #10','S10')]:
        for r in earlier[kk]:
            d=norm(r.get('doi') or r.get('citing_doi'))
            if not d:continue
            if r.get('OC',r.get('OpenCitations'))=='1':links[d].add((ss,'citing','OC_w03'))
            if r.get('S2',r.get('SemanticScholar'))=='1':links[d].add((ss,'citing','S2_w03'))
    oa=sorted(id2sources)
    P('oa_ids.json').write_text(json.dumps(oa,indent=1))
    missing=set(oa)
    for p in sorted(P('.').glob('graph*.json')):
        if p.name.endswith('.meta.json'):continue
        data=read(p)
        for r in data.get('results',[data]):
            oid=r['id'].rsplit('/',1)[-1];assert oid in id2sources
            missing.discard(oid)
            ds=norm(r.get('doi'))
            for k in id2sources[oid]:
                if not ds:noid.append([k,'ref','OA',oid,r.get('title') or '']);continue
                links[ds].add((k,'ref','OA'))
            if ds:
                titles[ds]=titles.get(ds) or r.get('title') or ''
                years[ds]=r.get('publication_year') or ''
    for p in sorted(P('.').glob('add*.json'))+[P('CuRh.json')]:
        if p.name.endswith('.meta.json'):continue
        data=read(p)
        r=data.get('message',data)
        if not isinstance(r,dict):continue
        ds=norm(r.get('DOI') or r.get('doi'))
        if ds not in links:continue
        if not titles.get(ds):titles[ds]=' '.join(r['title']) if isinstance(r.get('title'),list) else r.get('title') or ''
    if P("RWTH_datacite.json").exists():
        dat=read("RWTH_datacite.json")['data']['attributes'];d=norm(dat['doi'])
        if d in links:titles[d]=dat['titles'][0]['title'];years[d]=dat['publicationYear']
    final=[]
    for d,edges in sorted(links.items()):
        t=titles.get(d) or known.get(d) or ''
        final.append([d,t,years.get(d,''),int(present(t)),int(metal(t)),int(len({k for k,_,_ in edges})),','.join(sorted(old.get(d,[]))),mentioned(d),' '.join(sorted({k for k,u,_ in edges if u=='citing'})),' '.join(sorted({k for k,u,_ in edges if u=='ref'})),' '.join(':'.join(e) for e in sorted(edges))])
    save('links.csv','doi,title,year,keywords_CuZr_Hf,alloy,seeds,earlier,prior_notes,citing,references,trace',final)
    save('no_doi.csv','seed,way,source,id,title',noid)
    diff=sorted(i[0] for i in final if not i[1])
    P('missing.json').write_text(json.dumps(diff,indent=1))
    summary=[]
    for k,d in {**read('seeds.json'),**extra}.items():
        counts=Counter(e[1] for dd,lst in links.items() for e in {(a,b) for a,b,c in lst} if e[0]==k)
        summary.append([k,d,counts['citing'],counts['ref'],sum(k in x[8].split() and k in x[9].split() for x in final),int(k in extra)])
    save('seed_counts.csv','seed,doi,citing_doi,reference_doi,both,secondary',summary)
    core=[r for r in final if (set(r[8].split()+r[9].split())-extra.keys())]
    print('Core DOI',len(core),'Core not in three earlier groups',sum(not i[6] for i in core))
    print('Before',[(k,len(v)) for k,v in earlier.items()]);print(len(oa),'OA ref IDs, unmatched',len(missing),'DOI',len(final),'untitled',len(diff),'citing',sum(bool(i[8]) for i in final),'ref',sum(bool(i[9]) for i in final),'no DOI rows',len(noid))
    print('New DOI',sum(not i[6] for i in final),'keywords',sum(i[3] for i in final),'new keywords',sum(i[3] and not i[6] for i in final),'new metal',sum(i[4] and not i[6] for i in final))
    campaigns=read('queries.json');records=[];seen=set()
    for f in sorted(P('.').glob("bulk_*.json")):
        if f.name.endswith('.meta.json'): continue
        a=read(f);group=f.stem.split('_')[1]
        assert group in campaigns
        for i,r in enumerate(a['data']):
            d=norm((r.get('externalIds') or {}).get('DOI'));t=r.get('title','') or ''
            primary=d or r['paperId']
            suggest=bool(re.search('alloying|suction|cast |form[a-z -]*abilit|critical diameter|fabrication|addition|synthesis of|glass formation|doping|metallic glass formation|bulk glas|microalloy',t,re.I))
            records.append([group,i,r['paperId'],d,r.get('year'),t,int(metal(t)),int(suggest),int(d in old),int(d in links),int(primary in seen),(r.get('openAccessPdf') or {}).get('url','')])
            seen.add(primary)
    save('bulk_titles.csv','group,index0,id,doi,year,title,alloy,terms,earlier,graph,duplicate,open_url',records)
    print(Counter(z[0] for z in records),'S2 keyword total',len(records),'unique',len(seen),'not in earlier/graph',sum(not any(z[8:11]) for z in records),'subset terms',sum(z[7] and not any(z[8:11]) for z in records))
if __name__=='__main__':analysis()
