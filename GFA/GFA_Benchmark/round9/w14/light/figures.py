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

from PIL import Image, ImageDraw
import numpy as np

def loadpx(f):
 a=np.array(Image.open(D/f).convert('RGB')).astype(int)
 return a

# Local crops, no rescaling in the measurements.
orig=Image.open(D/'Acta_gr1_lrg.jpg')
orig.crop((102,38,1542,1340)).save(D/'Acta_a.png')
orig.crop((1770,28,3240,1330)).save(D/'Acta_b.png')
orig.thumbnail((1900,1000));orig.save(D/'map.png')
f4=Image.open(D/'Acta_gr4_lrg.jpg')
f4.crop((int(f4.width*.5),int(f4.height*.78),int(f4.width*.95),int(f4.height*.91))).save(D/'xrd_last.png')
# Cu, Mg, Yb vertices, local coordinates x,y in these crops, top left pixel (0,0)
panels={'a':[(41,1265),(1410,1261),(710,81)],'b':[(43,1269),(1433,1265),(722,68)]}
legend={'a':[(1227,385),(1226,456)],'b':[(1246,377),(1244,450)]}
def measures(im,x,y,contrast=55):
 x,y=int(round(x)),int(round(y))
 off=32
 patch=im[y-off:y+off+1,x-off:x+off+1]
 R,G,B=patch.transpose(2,0,1)
 m=(R-G>contrast)&(R>80)&(B<115)&(G<95)
 yy,xx=np.where(m); xx+=x-off;yy+=y-off
 assert len(xx)
 return dict(cx=round(float(np.mean(xx)),2),cy=round(float(np.mean(yy)),2),width=int(xx.max()-xx.min()+1),height=int(yy.max()-yy.min()+1),area=len(xx))
T3=[r for r in read(D/'S17.csv')if r['table']=='3']
rows=[]
for k,v in panels.items():
 a=loadpx(f'Acta_{k}.png')
 for tag in (6,7,8,10,11,12,13,'legend_1','legend_lt_1'):
  if isinstance(tag,int):
   s=T3[tag-1]
   f=s['formula'];c={i:float(q)for i,q in re.findall(r'([A-Z][a-z]?)([0-9.]+)',f)}
   x,y=np.dot([c[e]*.01 for e in ('Cu','Mg','Yb')],v)
   label=s['Dc']
  else:
   x,y=legend[k][int(tag.endswith('lt_1'))];f='';label=''
  for z in [45,55,65]:
   h=measures(a,x,y,z)
   rows.append(dict(panel=k,asset=f'Acta_{k}.png',T3_row=tag,formula=f,Dc=label,RminusG=z,predicted_x=round(x,2),predicted_y=round(y,2),**h,distance=round(math.hypot(x-h['cx'],y-h['cy']),2)))

def emit(name,records):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as stream:
  h=csv.DictWriter(stream,fieldnames=list(records[0]),lineterminator='\n')
  h.writeheader();h.writerows(records)
# The 1.5 mm class is not shown separately in the legend. Compare with nearby
# unobstructed T3.6,7,8 (1.5 mm) and T3.11,13 (1 mm) nominal anchor groups.
est=[]
for k in panels:
 for z in (45,55,65):
  a={r['T3_row']:r['area']for r in rows if r['panel']==k and r['RminusG']==z}
  control={'1.5':np.mean([a[6],a[7],a[8]]),'1.0':np.mean([a[11],a[13]]),'<1':a['legend_lt_1']}
  for i in (10,12):
   d={label:abs(a[i]-value)for label,value in control.items()};fav=min(d,key=d.get)
   est.append(dict(panel=k,RminusG=z,T3_row=i,formula=T3[i-1]['formula'],area=a[i],mean_lt1=control['<1'],mean_1p0=control['1.0'],mean_1p5=control['1.5'],closest=fav))
   assert fav==('1.0'if i==10 else '<1')
assert max(r['distance']for r in rows)<10
emit('acta_pixels.csv', rows)
emit('acta_controls.csv', est)
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def pdftext(f):
 with pm.open(f)as d: return [' '.join(p.get_text().split())for p in d]
assert (D/'ETHActa.pdf').read_bytes()==Path('expansion/rare/MgCuYb.pdf').read_bytes()
copy=next(Path('expansion/rare').glob('Electron_band_theory*.pdf'))
assert pdftext(copy)[1:]==pdftext(D/'ETHNature.pdf')==pdftext(D/'PMC.pdf')
import xml.etree.ElementTree as ET
def cell(p):return ''.join(''.join(p.itertext()).split()).replace('—','-').replace('−','-')
def normalize(x):return x.replace('\u2009','').replace('\u200a','')
L=read(D/'L17.csv')
xml=[]
for key in ('PMC.txt','EU.txt'):
 tree=ET.parse(D/key)
 tabs=tree.findall('.//table-wrap')
 assert len(tabs)==4
 for i,t in enumerate(tabs,1):
  for j,r in enumerate(t.findall('.//tbody/tr'),1):
   f=cell(r[0]).split('[')[0];zc=cell(r[1])if i!=4 else'';dc=cell(r[2 if i!=4 else 1])
   ref=next(t for t in L if (t['table'],t['row'])==(str(i),str(j)))
   xyz=dict(asset=key,table=i,row=j,formula=f,Zc=zc,Dc=dc,agrees=int((f,zc,dc)==tuple(ref[u]for u in ['formula','Zc','Dc'])))
   xml.append(xyz)
emit('jats.csv',xml)
assert len(xml)==94 and all(q['agrees']for q in xml), [t for t in xml if not t['agrees']]
print('Both Acta maps support nominal T3.10=1 mm and T3.12 symbol <1 mm; not independent measurements. JATS matches all table rows.')

