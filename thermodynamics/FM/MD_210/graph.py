"""Контроль по оригиналам статей. Для повторения укажите оба PDF в порядке публикации."""
import io,sys,csv,hashlib,json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
import fitz
from collections import Counter
from statistics import mean
root=Path(__file__).resolve().parent
def loc(el,x,h):
 if el=='Al':
  y=204.8-18.8*x-26.2*h
  return (677.15+.00255*(y-74)+2581.5*x,y)
 return (345-.0030*(103.3-18.75*h)+1591.0*x,103.3-18.75*h)
def xy(el,u,v):
 if el=='Al':
  x=(u-677.15-.00255*(v-74))/2581.5;return x,(204.8-18.8*x-v)/26.2
 return (u-345+.003*v)/1591.,(103.3-v)/18.75
def components(el,a):
 a=a<160
 index,n=ndi.label(a,np.ones((3,3)))
 for j,(v,u) in enumerate(ndi.find_objects(index)):
  h=v.stop-v.start;w=u.stop-u.start
  if w<10 or h<10 or w>70 or h>70:continue
  x,y=xy(el,(u.start+u.stop-1)/2,(v.start+v.stop-1)/2)
  if 0<x<1 and y<0:
   fill=(index[v,u]==j+1).mean()
   yield x,y,w,h,round(fill,3)
def kernel(el,run):
 t=np.arange(-31,32);y,x=np.meshgrid(t,t)
 box=np.maximum(abs(x),abs(y))
 if el=='Al':
  if run<=3: return box<=20
  return (box>=18)&(box<=20)
 if run<=3:return box<=12
 return (np.hypot(x,y)>=9.7)&(np.hypot(x,y)<=11.7)
def write(f,rr):
 with (root/'input'/f).open('w',encoding='utf-8',newline='')as fp:
  w=csv.DictWriter(fp,list(rr[0]));w.writeheader();w.writerows(rr)
data=json.loads((root/'input/additions.json').read_text(encoding='utf-8'))
focus={t['code']:t for t in data if t['focus']}
order=['AN-2.03','AN-2.04','AN-5.04','AN-5.11','CN-2.08','CN-2.13','CN-2.23','CN-2.33']
ex=[];metrics=[]
for el,fn,j in zip(['Al','Cu'],sys.argv[1:],[9,7]):
 f=fitz.open(fn);p=f[j];u=next(u for u in p.get_images(full=True)if p.get_image_bbox(u).x0<200 and p.get_image_bbox(u).y0<140)
 png=Image.open(io.BytesIO(f.extract_image(u[0])['image'])).convert('L')
 if el=='Al':png=png.crop((3500,2590,png.width,png.height))
 a=np.asarray(png)
 cs=list(components(el,a))
 assert len(cs)>0
 for code in order:
  r=focus[code]
  if r['base']!=el:continue
  bounds=(43,48) if el=='Al' else (26,29)
  cand=[(x,y,w,h) for x,y,w,h,fill in cs if abs(r['H']-y)<.22 and bounds[0]<=w<=bounds[1] and bounds[0]<=h<=bounds[1]]
  assert cand
  x,y,w,h=min(cand,key=lambda e:abs(e[0]-r['x']))
  ex.append(dict(code=code,x_marker=round(x,6),H_marker=round(y,4),width_px=w,height_px=h,candidates=len(cand)))
 for r in data:
  if r['base']!=el:continue
  if r['step']==1:n=np.array([r['n0_A'],r['n0_Ni'],r['n0_Zr']])
  xb=n[0]/sum(n);n[[el,'Ni','Zr'].index(r['add'])]+=r['amount'];xe=n[0]/sum(n)
  if not r['focus']:continue
  mask=kernel(el,r['run'])
  def black(x):
   u,v=map(round,loc(el,x,r['H']))
   return round(float(np.mean(a[v-31:v+32,u-31:u+32][mask]<160)),7)
  metrics.append(dict(code=r['code'],print_black=black(r['x']),mid_black=black((xb+xe)/2),end_black=black(xe),before_black=black(xb)))
assert len(metrics)==210 and len(ex)==8
write('figure_210.csv',metrics);write('markers_8.csv',ex)
print(ex)
