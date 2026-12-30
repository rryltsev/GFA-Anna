"""Resolve literal DOI fragments in full-page text, preserving all occurrences. No web in this step."""
from round9.w14.plan import *
from round9.w14.patent.read import rows
from urllib.parse import quote
import csv,re,unicodedata,pymupdf,itertools
A1=D/'supp'
def norm(s):return ' '.join(unicodedata.normalize('NFKC',s).lower().translate(str.maketrans({c:'-'for c in '−–‐—‑'})).split())
def refs():
    missing={r['doi']for r in rows(B/'ref_matches.csv')if r['relevant']=='unmatched'}
    assert len(missing)==55
    hit=[]
    for v in rows(B/'pdf_refs.csv'):
        d=v['doi']
        if d not in missing:continue
        with pymupdf.open(v['file'])as f:
            tx=norm(f[int(v['page'])-1].get_text());ix=tx.index(d)
            w=tx[ix:ix+120];s=re.sub(r'[\s​\xad]','',w)
        if d.endswith('j.mat-'):s=s.replace('j.mat-tod','j.mattod')
        if 'j.mesa.'in d:s=s.replace('j.mesa.','j.msea.')
        part=s.split('/',1)[1]
        match=re.match(r'(?:j\.[a-z]+\.\d{4}\.(?:\d{2}\.\d{3}|\d{6})|s?\d{4}-\d{3}[0-9x]\(\d\d\)\d{5}-[0-9x]|s\d{5}-\d{3}-\d{4,5}-[0-9a-z]|nmat\d{4}|1\.\d{7}|09500839\.\d{4}\.\d{7}|0034-4885/77/4/042501|0953-8984/16/21/020|physrev(?:b|lett)\.\d{2}\.\d{6}|matertrans(?:1989)?\.\d{2}\.\d+|www\.scientific\.net/(?:msf|jmnm)\.\d+(?:-\d+)?\.\d+|\(sici\)[^>]+>3.0.co;2-2)',part)
        assert match,(d,part)
        doi=d.split('/')[0]+'/'+match[0]
        fix='journal typo checked by title'if 'j.mesa.'in d else ('remove hyphen within journal'if d.endswith('j.mat-')else 'restore continuation')
        hit.append([d,v['file'],v['page'],doi,fix])
    assert len(hit)==67
    return hit
def main(record=False,seed=False):
    hit=refs();dois=sorted({r[3]for r in hit})
    batches={'fix%d.json'%i:'https://api.crossref.org/works?filter='+quote(','.join('doi:'+k for k in dois[i:i+17]),safe='/:,')+'&rows=20&select=DOI,title,published,URL,author'for i in range(0,len(dois),17)}
    file=A1/'batch2.json'
    if seed:
        assert not file.exists()
        file.write_text(json.dumps(batches,indent=2),encoding='utf-8')
        print('Recovered candidates',len(dois));return
    assert js(file)==batches
    data={u['DOI'].lower():' '.join(u.get('title',[]))for p in batches if (A1/p).exists()for u in js(A1/p)['message']['items']}
    for p in A1.glob('single_*.json'):
        m=js(p)['message'];data[m['DOI'].lower()]=' '.join(m['title'])
    z=[v+[data.get(v[3],''),'matched'if v[3]in data else 'no confirmation']for v in hit]
    name=D/'repaired.csv';cols='fragment file page candidate method title status'.split()
    if record:
        assert not name.exists()
        with name.open('w',encoding='utf-8-sig',newline='')as out:
            w=csv.writer(out);w.writerow(cols);w.writerows(z)
    assert [list(v.values())for v in rows(name)]==z
    print('Fragments 55 occurrences 67 recovered',len(dois),'matched',len(set(data)&set(dois)))
if __name__=='__main__':main('--record'in sys.argv,'--seed'in sys.argv)
