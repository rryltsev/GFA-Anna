"""Local and read-only by default. --save makes own inventories, without changing readings."""
from audit import *
def check():
    secondary(control())
    from review import review
    review()
    from patent import patent
    patent()
    assert 'Tb55Co20Al25' in text('../supp/Du_oa.json')
    assert 'at least 10 mm' in ' '.join(text('../supp/Xu_oa.json').split())
    before=set((R8/'mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines())
    strict={r['system']for r in rows(R8/'observations.csv')}
    exclude={r['system']for r in rows(R8/'light/excluded.csv')}
    assert len(before)==762 and len(strict)==9 and len(exclude)==772
    assert before|strict|{'Ag-P-Pt'}==exclude
    past=[R8/'Резерв.csv',base/'round9/Резерв_01.csv']+[base/f'round9/w{i:02}/Резерв_{i:02}.csv' for i in range(2,14)]
    old=set()
    for f in past:
        for row in rows(f,';'):
            k=tuple(sorted(formula(row['Состав, ат.%']).items()))
            assert k not in old
            old.add(k)
    assert len(old)==111
    head=(base/'round9/w13/independent/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
    savecheck('reserve.csv',head,[])
    # Independent route from the 14 endnotes and every nominal of Table S1.
    with zipfile.ZipFile('Tb24_supp.docx')as z:
        w=ET.fromstring(z.read('word/document.xml'))
        n=ET.fromstring(z.read('word/endnotes.xml'))
    attr='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}id'
    ref={x.attrib[attr]:''.join(y.text or ''for y in x.findall('.//{*}t')).strip('[] ')for x in n.findall('.//{*}endnote')}
    assert sum(bool(v)for v in ref.values())==14
    t=w.findall('.//{*}tr')
    assert len(t)==53 and all(not re.search('iameter|Dmax|\\(mm\\)',v) for v in cells(t[0]))
    table=[]
    for j,x in enumerate(t[1:],2):
        val=cells(x)
        if val[0]:
            i=int(val[0]);mark=x.find('.//{*}endnoteReference')
            src=ref[mark.attrib[attr]] if mark is not None else val[-1]
            assert src and (mark is not None or i==1)
        f=val[1]
        el=re.findall('[A-Z][a-z]?',f)
        system='-'.join(sorted(el))
        if len(el)!=3:s='other_n'
        else:
            nom=tuple(sorted(formula(f).items()))
            if system in exclude:s='excluded'
            elif nom in old:s='prior'
            else:s='check'
        table.append((j,i,f,system,s,src))
    savecheck('Jin_S1.csv','row,group,formula,system,control,reference',table)
    print('Jin S1:',Counter(r[4]for r in table))
    print('Unmasked not in reserve:',','.join(r[2]for r in table if r[4]=='check'))
    downloads=[]
    for p in sorted(P().glob('*.meta.json')):
        item=obj(p);key=item['name'];q=P(key)
        assert item['source'].startswith('https://')
        if 'error' in item:
            assert not q.exists()
            status=item['error']
        else:
            assert q.is_file() and item['size']==q.stat().st_size and item['sha256']==digest(q)
            if q.suffix in ['.jpg','.png']:
                with Image.open(q)as im:im.verify()
            elif q.suffix=='.pdf':
                with fitz.open(q)as d:assert len(d)==item['pages']>0
            elif q.suffix=='.json':assert isinstance(obj(q),dict)
            status='verification page only' if key=='Pr.html' else 'retrieved'
        downloads.append([key,item['source'],item.get('status',''),status,item.get('sha256','')])
    savecheck('downloads.csv','name,url,http,status,sha256',downloads)
    for seq in ('readings.csv','Ho_tilt.csv'):
        for r in rows(seq):
            assert r['source'].startswith('https://') and P(r['asset']).is_file()
    assert digest('Zhao2018.pdf')==digest('Zhao181.pdf')
    paths=past+[R8/'light/excluded.csv',R8/'mining/excluded.txt',base/'round9/w13/independent/reserve.csv',base/'round9/w09/method/extra.csv',base/'round9/w14/supp/Du_oa.json',base/'round9/w14/supp/Xu_oa.json']
    savecheck('prior.csv','file_from_GFA_Benchmark,sha256',[[p.relative_to(base).as_posix(),digest(p)]for p in paths])
    print(len(downloads),'direct requests,',sum(bool(z[-1])for z in downloads),'local downloads')
    assert len(old)==111 and not rows('reserve.csv')
    assert all(v['doi'] in v['url'] for v in rows('queue.csv'))
    assert digest('readings.csv')==obj('first_reading.json')['reading_files']['readings.csv']
    print('Controls: 762 + 9 + 1 systems, 111 distinct previous ternary reserve keys, no new reserve')
    for doc in ['README.md','notes.md']:
        for url in re.findall(r'\]\(([^)]+)\)',text(doc)):
            assert url.startswith('https://')or P(url.split('#')[0]).is_file(),url
    for title in ['search.json','ce_search.json','patent_search.json']:
        assert all(isinstance(k['queries'],list) and len(k['queries'])>=1 for k in obj(title))
    files=[f for f in sorted(P().glob('*'))if f.is_file() and f.name!='bundle.csv']
    savecheck('bundle.csv','filename,size_bytes,sha256',[[p.name,p.stat().st_size,digest(p)]for p in files])
    print('Internal references and',len(files),'files in bundle checked.')
if __name__=='__main__':check()
