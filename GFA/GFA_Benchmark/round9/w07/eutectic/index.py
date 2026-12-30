"""Local citation graph, using previous patent HTML files, searchable nonpatent literature and spelling variants."""
from pathlib import Path as P
import csv,json,io,unicodedata,re,sys,html
from hashlib import sha256
from collections import Counter,defaultdict
D=P('round9/w07/eutectic');I=D/'prior.json'
def load(p):return json.loads(p.read_bytes())
def digest(p):return sha256(p.read_bytes()).hexdigest()
def text(s):return ' '.join(html.unescape(re.sub(r'<[^>]+>',' ',s)).split())
def norm(t):return re.sub('[^a-z0-9一-鿿ぁ-んァ-ン가-힣]','',unicodedata.normalize('NFKC',t).lower())
def save(name,cols,rows):
    f=D/(name+'.csv')
    b=io.StringIO(newline='');w=csv.writer(b);w.writerow(cols.split());w.writerows(rows)
    data=b.getvalue().encode('utf-8-sig')
    if '--record'in sys.argv:
        assert not f.exists(),name
        f.write_bytes(data)
    assert f.read_bytes()==data,name
def rd(n):return list(csv.DictReader((D/(n+'.csv')).open(encoding='utf-8-sig')))
def prop(s,k):
    v=re.search(r'<(?:span|td|dd)[^>]*itemprop="'+k+r'"[^>]*>(.*?)</(?:span|td|dd)>',s,re.S)
    return text(v[1])if v else ''
def infos(p):
    s=p.read_text(encoding='utf8',errors='replace')
    f=re.findall(r'<section itemprop="family".*?<h2>ID=(\d+)',s,re.S)
    title=prop(s,'title')
    num=prop(s,'publicationNumber')or p.stem
    return s,num,f[0]if f else '',title
def related(s):
    for k,t in re.findall(r'<tr itemprop="([a-zA-Z]+)"[^>]*>(.*?)</tr>',s,re.S):
        if k in ('pubs','countryStatus','applications','detailedNonPatentLiterature','similarDocuments','backwardReferences','backwardReferencesOrig','forwardReferences','forwardReferencesOrig'):
            yield k,prop(t,'publicationNumber'),prop(t,'title')or text(t),prop(t,'publicationDate')
def tags(t):
    pats={
       'bmg':r'bulk.*?(amorph|metall.*glass|glass[y -].*alloy)|metallic.glass|^amorphous (?:metal |alloy)|块体非晶|大块非晶|非晶合金|金属玻璃|バルク金属ガラス|비정질.*합금',
       'low':r'low.(?:melting|glass.trans|temperat)|eutectic|solder|fusible|gallium|antimon|telluri|indium|bismuth|lead.based|tin.base|zinc.base|germanium|低熔点|共晶|锑|锡基|锌基|焊料|铋|镓|铟|碲|[a-zA-Z)](?:\d+|\W)(?:Ga|In|Te|Sn|Bi|Sb)\d',
       'rare':r'cerium|lanthan|rare.earth|praseodym|neodym|ytterb|gadol|scandium|samarium|holmium|dyspro|erbium|lutet|铈|镧|稀土|钆|钕|镝|铽|镨|铕|钪|钐|铒|镱|铥|钬',
       'tri':r'ternary|quasi.binary|pseudo.binary|three.component|三[元组]|三成分|three.element',
       'size':r'critical.{0,26}(?:diameter|thickness|casting)|mould.cast|mold.cast|amorphous.rod|临界直径|非晶棒',
       'gfa':r'glass.{0,2}form(?:ing|ation|abil)|非晶形成|玻璃形成',
       'foils':r'powder|ribbon|foil|sputter|thin.film|coating|帯|带材|薄膜|涂层|粉末',
    }
    return '|'.join(a for a,b in pats.items()if re.search(b,t,re.I))
def main():
    if '--lock'in sys.argv:
        assert not I.exists()
        paths={}
        for root in [P('expansion'),*sorted(P('.').glob('round*'))]:
            for p in sorted(root.rglob('*.html')):
                if D.parent in p.parents or p.stat().st_size<2000:continue
                s=p.read_bytes()[:50000]
                if b'itemprop="publicationNumber"' in s or b'itemprop="applicationNumber"' in s:
                    paths[p.as_posix()]=digest(p)
        I.write_text(json.dumps(paths,indent=1,ensure_ascii=False),encoding='utf8')
    idx=load(I)
    old=set();files=[];links=defaultdict(list);npl=defaultdict(list);seen=set()
    for name,h in idx.items():
        p=P(name);assert digest(p)==h
        s,n,f,t=infos(p)
        if n in seen:continue
        seen.add(n);old.add(n)
        rows=list(related(s))
        files.append([name,n,f,t,len(rows)])
        for k,a,b,c in rows:
            if k in ('pubs','countryStatus','applications'):
                if a:old.add(a)
            elif a:links[a].append((n,b,k,c))
            elif b and len(norm(b))>5:npl[norm(b)].append((n,b,k,c))
    save('parents','path publication family title rows',files)
    records=[]
    for no,rows in links.items():
        c=Counter(x[1] for x in rows)
        name=c.most_common(1)[0][0];v=tags(' '.join(c))
        records.append([no,name,v,int(no in old),len(set(r[0]for r in rows)),len(rows),'|'.join(sorted(set(r[0]for r in rows))),'|'.join(sorted(set(r[2]for r in rows)))])
    save('links','publication title tags cached_or_related parents count citations kind',records)
    a=load(P('round9/w06/minor/history.json'))
    titles={norm(r['title'])for r in csv.DictReader(P('round9/w06/minor/index.csv').open(encoding='utf-8-sig'))if r['title']}
    rec=[]
    for key,rows in npl.items():
        name=rows[0][1]
        rec.append([name,tags(name),int(key in titles),len(set(r[0]for r in rows)),len(rows),'|'.join(sorted(set(r[0]for r in rows))),'|'.join(sorted(set(r[2]for r in rows)))])
    save('npl','title tags exact_title_w06 parents count citations kind',rec)
    print(len(idx),'inputs',len(files),'different publication nos',len({x[2]for x in files if x[2]}),'family ids')
    print('patent links',len(records),'total',sum(x[5]for x in records),'new or unknown',sum(x[3]==0 for x in records),'non-patent citations',len(rec),'total',sum(x[4]for x in rec))
if __name__=='__main__':main()
