from pathlib import Path
import os, sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import csv,re,json,collections,itertools,hashlib,math,pymupdf as pm
from pathlib import Path
def read(path,sep=','):
 with Path(path).open('r',encoding='utf-8-sig',newline='',errors='replace')as f:return list(csv.DictReader(f,delimiter=sep))
def load(p):return json.loads((D/p).read_text('utf8'))
def pg(n):
 with pm.open(D/(n+'.pdf'))as z:
  return [' '.join(p.get_text().split())for p in z]
def hit(n,s,maxn=5,left=40,right=40):
 for i,p in enumerate(pg(n)):
  m=re.search(s,p,re.I)
  if not m:continue
  print(i+1,p[max(0,m.start()-left):m.end()+right])
  maxn-=1
  if not maxn:break

source_files={'L17':next(Path('expansion/rare').glob('Electron_band_theory*.pdf')),'S17':Path('expansion/rare/MgCuYb.pdf')}

from PIL import Image
pages={'L17':range(3,11),'S17':range(2,9)}
for key,file in source_files.items():
 with pm.open(file)as src:
  for n in pages[key]:
   p=src[n-1]
   f=1.85
   pix=p.get_pixmap(matrix=pm.Matrix(f,f),alpha=False)
   img=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
   img.save(D/f'{key}_{n}.png')

for k,n,rect,f in [('L17',6,(150,45,294,81),'row1'),('L17',6,(440,291,550,459),'fig3'),('S17',3,(31,611,194,742),'T1'),('S17',5,(31,611,194,742),'T2'),('S17',6,(37,62,199,224),'T3'),('S17',5,(29,304,303,451),'correction'),('S17',7,(156,607,257,680),'f4b')]:
 with pm.open(source_files[k])as d:
  d[n-1].get_pixmap(matrix=pm.Matrix(5,5),clip=pm.Rect(rect)).save(str(D/f'{k}_{f}.png'))

