"""Read only published data without running macros or following embedded links."""
from pathlib import Path as P
import zipfile,xml.etree.ElementTree as et,openpyxl,pymupdf,re
D=P('round9/w12/supp')
def clean(s):return ' '.join(str(s if s is not None else '').strip().split())
def doc(p):
    with zipfile.ZipFile(p)as src:
        r=et.fromstring(src.read('word/document.xml'))
    def val(elem):
        return clean(''.join(t.text or ''for t in elem.iter()if t.tag.rsplit('}',1)[-1]in ('t','delText')))
    paras=[val(elem)for elem in r.findall('./{*}body/{*}p')]
    ts=[[[val(c)for c in row.findall('./{*}tc')]for row in table.findall('./{*}tr')]for table in r.findall('.//{*}tbl')]
    return [a for a in paras if a],ts
def excel(p):
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    try:
        for s in w:
            yield s.title,[[clean(x)for x in r]for r in s.values]
    finally:w.close()
def grab(i,ext='docx',j=1):return D/f'{i}_mmc{j}.{ext}'
def table(i,j=1,wd=1):return doc(grab(i,j=wd))[1][j-1]
def pages(p):
    with pymupdf.open(p)as f:return [clean(pg.get_text()) for pg in f]
if __name__=='__main__':
    for p in sorted(D.glob('*mmc*')):
        print(p.name)
        if p.suffix=='.docx':
            a,t=doc(p)
            print('|'.join(a)[:100],len(t),[len(b)for b in t][:12])
            for n,b in enumerate(t):
                if n<5 or len(b)>20:print(n+1,','.join(b[0])[:128])
        if p.suffix=='.pdf':
            a=pages(p);print(len(a),a[0][:118])
        if p.suffix=='.xlsx':
            for s,k in excel(p):print(s,len(k),','.join(k[0])[:132])
