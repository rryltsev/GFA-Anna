"""Recover PII only from explicit primary Crossref records, flag old auxiliary requests."""
from pathlib import Path as P
import json,sys,csv,re,hashlib
from collections import defaultdict,Counter
D=P('round9/w10/supp')
indexes=['round6/light/openalex','round8/light/index','round8/mining/catalog','round9/w06/cu/title_screen','round9/w06/minor/index','round9/w06/ni/exforward','round9/w07/rare/index_screen','round9/w08/union','round9/w09/union']
prior=[P(x+'.csv')for x in indexes]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(n,cols,rows):
    import io
    f=io.StringIO(newline='')
    w=csv.writer(f,lineterminator='\n')
    w.writerow(cols.split())
    w.writerows(rows)
    p=D/(n+'.csv')
    if '--record'in sys.argv and not p.exists():p.write_text(f.getvalue(),encoding='utf-8-sig',newline='')
    assert p.read_bytes().decode('utf-8-sig')==f.getvalue(),p
def read(p):
    with p.open('r',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def load(n):return read(D/(n+'.csv'))
def scan():
    refs={};tried=defaultdict(list);aux=defaultdict(list)
    for name in sorted(P('.').rglob('*')):
        if name.suffix not in ('.json','.jsonl','.py','.csv','.md','.html','.txt','.tsv')or not name.is_file()or set(('local_lib','w10','node_modules','__pycache__','.git','literature_request'))&set(name.parts):continue
        b=name.read_bytes()
        if name.suffix=='.json' and b'"alternative-id"'in b:
            try:v=json.loads(b.decode('utf-8-sig'))['message']
            except Exception:continue
            if not isinstance(v,dict)or 'DOI'not in v:continue
            doi=v['DOI'].lower()
            if not doi.startswith('10.1016/'):continue
            pii=next((p for p in v.get('alternative-id',[])if re.fullmatch('S[0-9X]{16}',p)),None)
            if not pii:continue
            title=' '.join(re.sub('<[^>]*>','',v.get('title',[''])[0]).split())
            key=(doi,pii)
            if key not in refs:refs[key]=[title,name.as_posix(),digest(name)]
        if b'-mmc'in b:
            for pii,n in set(re.findall(rb'(S[0-9X]{16})-(mmc\d+\.\w{1,7})',b)):
                tried[(pii.decode(),n.decode())].append(name.as_posix())
        if b'figshare' in b or b'zenodo' in b or b'10.1021/'in b:
            for u in set(re.findall(rb'\b(?:figshare[./](?:articles/|files/)?[0-9]{5,}|zenodo[./](?:records/)?[0-9]{5,}|10\.1021/[\w.\-]+\.s00\d)',b,re.I)):
                aux[u.decode().lower()].append(name.as_posix())
    write('archive','doi pii title source sha256',[[*k,*a]for k,a in sorted(refs.items())])
    write('tested','pii filename locations',[[*k,'|'.join(v)]for k,v in sorted(tried.items())])
    write('old_suppl','id locations',[[k,'|'.join(v)]for k,v in sorted(aux.items())])
    print('old IDs',len(refs),len(tried),len(aux))
def union():
    um=defaultdict(dict)
    for f in prior:
        for row in read(f):
            k=re.sub('^https?://(dx[.])?doi[.]org/','',row['doi'].lower().strip())
            if not k.startswith('10.')or not row['title']:continue
            um[k][f.as_posix()]=row['title']
    a={r['doi']:r for r in load('archive')}
    for k,r in a.items():um[k][r['source']]=r['title']
    v={x['pii']for x in load('tested')}
    hits=[]
    for doi,entries in sorted(um.items()):
        title=max(entries.values(),key=len)
        if not re.search(r'amorphous|metallic glass|glass[-– ]?forming|glass[-– ]?formation|glassy allo|vitrification',title,re.I):continue
        tgt=any(re.search(r, title,re.I)for r in [r'critical (?:casting )?(?:diameter|thickness|size)',r'glass[-– ]?forming ability',r'bulk (?:metallic glass|amorphous|glass(?:y)? alloy)',r'ternary.*(?:glass form|glassy|metallic glasses)'])
        pii=a.get(doi,{}).get('pii','')
        hits.append([doi,title,pii,int(pii in v),int(tgt),'|'.join(entries.keys())])
    write('literature','doi title pii tried target indexes',hits)
    print(len(um),len(hits),sum(x[4]for x in hits))
if __name__=='__main__':
    if '--scan'in sys.argv:scan()
    union()

