"""Local acquisition check. DOI on page one can also be a translation, reference, supporting material or an abstract."""
from .metadata import *
from round9.w14.scan.extract import cached
import pymupdf
pymupdf.TOOLS.mupdf_display_warnings(False)
pymupdf.TOOLS.mupdf_display_errors(False)
def sources_local():
 paths=[]
 for ext in ['*.pdf','*.html','*.htm']:
    for p in sorted(P().glob('**/'+ext)):
        if D in p.parents or 'local_lib'in p.parts or 'tmp'in p.parts:continue
        paths.append(p)
 for project in ['.gfa_work','.ext','.chapter','.negative_control','GFA-Anna']:
    paths.extend(sorted((P('..')/project).rglob('*.pdf')))
 return paths
def windows(data,m=8):
 return {data[i:i+m]for i in range(len(data)-m+1)}
def htmltext(b):
 text=b.decode('utf-8',errors='ignore')
 s=html.unescape(text)
 raw=' '.join(re.findall(r'(?is)<(?:title\b|meta\b)[^>]*>(?:[^<>]+</title>)?',s))
 s=re.sub(r'(?is)<(style|script|svg)\b.*?</\1>',' ',s)
 tx=clean(s)[:5500]
 return raw[:4500],tx,len(re.findall('(?i)<p[ >]',s))
def head(p,h,ocr):
 if p.suffix.lower()=='.pdf':
    with pymupdf.open(p)as f:
        if f.needs_pass or not len(f):raise ValueError()
        meta=' '.join(str(f.metadata.get(k)or'')for k in ['title','subject','author','keywords'])
        w=[(f[i].get_text()+' '+ocr.get((h,i+1),'')) for i in range(min(len(f),2))]
        return meta,' '.join(w),len(f)
 return htmltext(p.read_bytes())
def inventory(record=False):
 path=D/'inventory.json'
 if record:emit(path,[p.as_posix()for p in sources_local()])
 return [P(z)for z in js(path)]
def main(record=False,extend=False):
 papers=csvrows(D/'references.csv');idx={int(z['no']):alnum(z['title'])for z in papers}
 abbr={int(z['no']):alnum(z['alias'].split('|')[0]) for z in papers if len(z['alias'])>=8}
 # Normalize two Crossref bilingual titles and inline math in IEEE metadata for matching.
 for n in [75,83,105,107]:
    s=next(r['Статья']for r in active()if int(r['№'])==n)
    if n==75:s=s.split('1997). ')[1].split('. ' )[0]
    elif n==83:s=s.split('1970). ')[1].split('. ')[0]
    elif n==105:s=s.split('1969). ')[1].split('. ')[0]
    else:s=s.split('2008). ')[1].split('. ')[0]
    idx[n]=alnum(s)
 assert min(map(len,idx.values()))>=20
 tokens={n:windows(s)for n,s in idx.items()}
 byword=collections.defaultdict(set)
 for n,ww in tokens.items():
    for a in ww:byword[a].add(n)
 doiidx={s.lower().replace('-',''):n for n,s in scope().items()}
 pattern=re.compile('|'.join(re.escape(x)for x in sorted(doiidx,key=len,reverse=True)))
 hashes={r['file']:r['sha256']for r in csvrows(B/'pdf_unique.csv')}
 ocr=collections.defaultdict(str)
 for path,page,full,rows in cached():
    if page<=2:ocr[hashes[path],page]+=' '+' '.join(x[2]for x in rows)
 db={};scan=[];details=[];dup=[]
 additions=[];details2=[];late=js(S/'chen112.json')['message']
 allid=dict(doiidx);allid[late['DOI'].lower().replace('-','')]=112
 allt=dict(idx);allt[112]=alnum(late['title'][0])
 def supplement(p,h,meta,tx,n,earlier):
    s=unquote(meta+' '+tx);plain=re.sub(r'[\s‐−–—‑\xad\u200b-]','',s.lower())
    body=alnum(tx);name=alnum(meta)
    for u,i in allid.items():
        if earlier and i!=112:continue
        match=u in plain;loc='head'if allt[i]in name else('body'if allt[i]in body else'')
        if match or loc:details2.append([i,p.as_posix(),h,n,int(match),loc])
 for p in inventory(record):
    digest=sha(p);name=p.as_posix()
    if digest in db:dup.append([name,db[digest],digest]);continue
    db[digest]=name
    try:meta,tx,n=head(p,digest,ocr)
    except Exception as e:
        scan.append([name,digest,0,0,0,type(e).__name__]);continue
    supplement(p,digest,meta,tx,n,True)
    plain=(meta+' '+tx);raw=re.sub(r'[\s‐−–—‑\xad\u200b-]','',unquote(plain).lower())
    matches={doiidx[t[0]]for t in pattern.finditer(raw)}
    body=alnum(tx);m=alnum(meta);joined=m+' '+body;freq=collections.Counter()
    for w in windows(joined):
        if w in byword:freq.update(byword[w])
    titles={i for i,v in freq.items()if v>=len(tokens[i])*.64}
    aliases={i for i,v in abbr.items()if v in joined}
    for no in sorted(matches|titles|aliases):
        where='head' if idx[no]in m else('body'if idx[no]in body else'')
        details.append([no,name,digest,n,len(tx),int(no in matches),where,round(freq[no]/len(tokens[no]),4),int(no in aliases),len(matches)])
    scan.append([name,digest,n,len(meta),len(tx),'ok'])
 save('library.csv','file sha256 pages_or_paragraphs meta_size head_size status',scan,record)
 save('copies.csv','file same_as sha256',dup,record)
 save('local_links.csv','no file sha256 pages_or_paragraphs head_size doi title overlap alias total_dois',details,record)
 for p in sorted(p for p in D.rglob('*')if p.suffix.lower()in ['.pdf','.html','.htm']and p.is_file()):
    h=sha(p)
    if h in db:additions.append([p.as_posix(),h,'duplicate',db[h],0]);continue
    db[h]=p.as_posix()
    try:meta,tx,n=head(p,h,ocr)
    except Exception as e:additions.append([p.as_posix(),h,type(e).__name__,'',0]);continue
    additions.append([p.as_posix(),h,'ok','',n])
    supplement(p,h,meta,tx,n,False)
 save('review_files.csv','file sha256 status alias pages_or_paragraphs',additions,extend)
 save('review_links.csv','no file sha256 pages_or_paragraphs doi title',details2,extend)
 print('Update W15',len(additions),collections.Counter(t[2] for t in additions),'hits',len(details2))
 print('Candidates',len(details),'Files',len(scan),'duplicate copies',len(dup),'PDF',sum(t[0].lower().endswith('.pdf')for t in scan),'Errors',sum(row[-1]!='ok'for row in scan))
if __name__=='__main__':main('--record'in sys.argv,'--extend'in sys.argv)
