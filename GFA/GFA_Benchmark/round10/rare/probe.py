"""Local PDF probes. No documents or metadata are sent to external services."""
from pathlib import Path
import re,csv,hashlib,json,unicodedata,sys
from collections import Counter
import pymupdf as fitz
out=Path(__file__).resolve().parent
root=out.parents[1]
ids=[11,12,13,14,15,16,17,49,57,59,60,65,69,73,81,88,89,90,103,106]
def rows(file,sep=';'):
 with file.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
q={int(r['№']):r for r in rows(root/'literature_request/Очередь_09.csv')}
def file(i):return root/'papers-new-2'/f'{i}.pdf'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pages(i):
 with fitz.open(file(i))as d:return [' '.join(unicodedata.normalize('NFKC',p.get_text()).split())for p in d]
def find(i,patt=r'\bmm\b|[0-9]mm|diameter|D\s*max|critical\s+(?:size|thickness|casting)|Table\s*\d\s+|Fig\.\s*1\.',b=42,a=60,cnt=16):
 for n,p in enumerate(pages(i),1):
  m=re.findall('.{0,'+str(b)+'}(?:'+patt+').{0,'+str(a)+'}',p,re.I)
  if m:print(i,n,' || '.join(m[:cnt]))
def render(i,n,scale=1.2,region=None,tag=''):
 with fitz.open(file(i))as d:
  p=d[n-1]
  clip=p.rect if not region else fitz.Rect(*(a*b for a,b in zip(region,[p.rect.width,p.rect.height]*2)))
  imgs=out/'render';imgs.mkdir(exist_ok=True)
  path=imgs/f'{i}_{n}{tag}.png'
  if not path.is_file():p.get_pixmap(matrix=fitz.Matrix(scale,scale),clip=clip,alpha=False).save(path)
def titlecheck():
 for i in ids:
  p=pages(i)
  print(i,len(p),q[i]['DOI'],q[i]['DOI'].lower()in ''.join(''.join(p).lower().split()),p[0][:139])
if __name__=='__main__':titlecheck()
