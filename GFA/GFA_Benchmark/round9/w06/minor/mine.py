"""A title index, with conservative filtering for triage only. Nothing is auto-admitted."""
from round9.w06.minor.fetch import D,P,terms,json,sha256,sys
from round9.w06.minor.repository import terms as oterms
from round9.w06.minor.finalrecord import fields
from collections import defaultdict,Counter
from gfa_bench.data import ELEMENTS
from urllib.parse import unquote
import re,html,csv,unicodedata
T=P('round8/mining')
def plain(t):return ' '.join(re.sub('<[^>]+>','',html.unescape(str(t))).split())
def norm(t):return re.sub('[^a-z0-9一-龥]','',unicodedata.normalize('NFKC',t).lower())
def arr(v):return v if isinstance(v,list)else [v]if v else []
def get(p):return json.loads(p.read_bytes())
def elements(s):
    s=re.sub(r'\b(?:BMG|BMGs|ZrBMG|GFA|BMGs?|CALPHAD|SPS|MD|XRD|DSC|TEM|HREM|XPS|HRTEM|GFR|DFT|DTA|SRO|MRO|PdBMG|NMR|RE|TM|BMGC|BGS?|HEA|REs)\b',' ',s)
    s=re.sub(r'(?<=\d)[xyz](?=[A-Z]|\d|\b)',' ',s)
    s=unicodedata.normalize('NFKC',s).replace('In situ','in situ').replace('In Situ','in situ')
    matches=re.findall(r'(?<![a-zA-Z])(?:[A-Z][a-z]?)+(?![a-zA-Z])',s)
    return sorted({x for t in matches for x in re.findall('[A-Z][a-z]?',t)if x in ELEMENTS})
def rows():
    for p in sorted(D.glob('*.json'),key=lambda p: ('missing'in p.name,p.name)):
        if p.stem.startswith(('cross','phrase')):
            a=get(p)['message']['items']
            for i,x in enumerate(a):
                t=plain((x.get('title')or [''])[0]);doi=x['DOI'].lower()
                yield p.stem,i+1,t,doi,doi
        if p.stem.startswith(('oaire','half','missing')):
            a=arr(get(p)['response']['results']['result'])
            for i,row in enumerate(a):
                z=row['metadata']['oaf:entity']['oaf:result']
                titles=arr(z.get('title'));t=plain((next((s for s in titles if s.get('@classid')=='main title'),titles[0]if titles else {})).get('$',''))
                doi=next((x['$'].lower() for x in arr(z.get('pid')) if x.get('@classid')=='doi'),'')
                yield p.stem,i+1,t,doi,row['header']['dri:objIdentifier']['$']
    yield 'record296',1,*fields(D/'record296.xml')
def save(name,fields,rows):
    import io
    s=io.StringIO(newline='');w=csv.writer(s);w.writerow(fields.split());w.writerows(rows)
    if '--record'in sys.argv:(D/(name+'.csv')).write_bytes(s.getvalue().encode('utf-8-sig'))
    assert (D/(name+'.csv')).read_bytes()==s.getvalue().encode('utf-8-sig')
def mine():
    mask=set((T/'excluded.txt').read_text().splitlines())
    assert len(mask)==762
    with (T/'catalog.csv').open(encoding='utf-8-sig',newline='')as f:old=list(csv.DictReader(f))
    titles={norm(r['title'])for r in old}
    previous={r['doi'].lower().split('doi.org/')[-1]for r in old if r['doi']}
    existing=set();oldfiles=[]
    for root in [P('expansion'),P('literature_request')]+[P('round'+str(i))for i in range(1,10)]:
        for p in root.rglob('*.md'):
            if (root.name=='round9'and 'w06'in p.parts)or p.name=='Журнал.md'or re.search('09',p.name):continue
            if root.name=='round9' and len(p.parts)>1 and re.fullmatch('w[0-9]+',p.parts[1])and p.parts[1]>'w05':continue
            if p.as_posix()=='round9/README.md':continue
            oldfiles.append(p.as_posix())
    indexfile=D/'history.json'
    if '--history' in sys.argv:
        assert not indexfile.exists()
        indexfile.write_text(json.dumps({p:sha256(P(p).read_bytes()).hexdigest()for p in sorted(oldfiles)},ensure_ascii=False,indent=1),encoding='utf8')
    for name,digest in get(indexfile).items():
        p=P(name);assert digest==sha256(p.read_bytes()).hexdigest(),name
        for k in re.findall(r'10\.\d{4,9}/[a-z0-9_.;()/+-]+',unquote(p.read_text(encoding='utf-8-sig',errors='replace')).lower()):
            existing.add(k.rstrip(').'))
    allrows=list(rows());found={};counts=Counter()
    for name,n,t,doi,ident in allrows:
        counts[name]+=1
        key=doi or norm(t)or ident
        if key not in found:found[key]=[t,doi,ident,[]]
        found[key][-1].append(name+':'+str(n))
    out=[]
    for t,doi,uid,hits in found.values():
        relevant=bool(re.search(r'metallic glass|amorphous (?:alloy|metal)|glassy (?:alloy|rod)|glass[ -]?form|glass formation|forming ability|bulk glass|vitrification|bulk amorphous|非晶|金属ガラス|비정질',t,re.I))
        els=elements(t);s='-'.join(els)
        flags=[]
        if doi and doi.rstrip(').')in existing:flags.append('cited')
        if (doi and doi in previous)or norm(t)in titles:flags.append('R8_index')
        if len(els)==3 and s in mask:flags.append('762')
        marker=bool(re.search(r'\bternary|binary|minor|micro[ -]?alloy|small addition|trace addition|微量|少量|三元|critical (?:casting|diameter)|oxygen addition|metalloid addition',t,re.I))
        tag='new3'if relevant and not flags and len(els)==3 else 'marker'if relevant and not flags and marker else ''
        out.append([doi,uid,t,s,len(els),int(relevant),','.join(flags),tag,'|'.join(hits)])
    cols='doi record title symbols n_symbols topic overlap candidate occurrences'
    save('index',cols,out);save('screen',cols,[r for r in out if r[-2]])
    queries=[]
    for n,c in sorted(counts.items()):
        if n.startswith('cross'):term=terms[int(n[5:])]
        elif n.startswith('phrase'):term=['','bulk glassy alloys','bulk amorphous alloy','glass forming ability','bulk metallic glass'][int(n[-1])]
        elif n=='record296':term=oterms[2]
        else:term=oterms[int(re.findall(r'\d+',n)[0])]
        queries.append([n,term,c])
    save('search','file query rows',queries)
    for idx in [0,2,4,5,6,7]:
        ids=[u for name,n,t,d,u in allrows if (name.split('_')[0] in ['oaire'+str(idx),'missing'+str(idx),'half'+str(idx)]or idx==2 and name=='record296')]
        assert len(ids)==len(set(ids))==get(D/f'oaire{idx}.json')['response']['header']['total']['$']
    print('rows',len(allrows),'dedup keys',len(found),'different nonempty DOI',sum(bool(r[0])for r in out),'topics',sum(r[5]for r in out),'review',Counter(x[-2]for x in out))
    return out
if __name__=='__main__':mine()
