"""Numerical comparison of published traces, not raw diffraction or experimental independence."""
from pathlib import Path
import os,sys,hashlib,csv
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B);sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
from PIL import ImageDraw,ImageFont

import numpy as np,io
from PIL import Image
def profiles():
 with pm.open('round9/w08/cross/extra/Shao21.pdf')as z:
  p=z[1];ax=113.4097;bx=509.2297
  items=p.get_drawings()
  xps=np.arange(99,1555)
  xp=ax+(bx-ax)*(xps-90)/(1564-90)
  cols=[(0.,0.,0.),(1.,0.,0.),(0.,0.,1.)]
  sy=[]
  for c in cols:
   ys=[]
   for v in items:
    if v['color']==c and len(v['items'])>100:
     for cmd in v['items']:
      if cmd[0]=='l':ys.append(tuple(cmd[1]))
   assert len(ys)>2900
   x,y=np.array(sorted(ys)).T
   sy.append(np.interp(xp,x,y))
 with pm.open(D/'L043.pdf')as z:
  p=z[2]
  assert p.get_images()[0][0]==29
  a=np.asarray(Image.open(io.BytesIO(z.extract_image(29)['image'])).convert('RGB')).astype(float)
  assert a.shape==(1260,1594,3)
 def getcurve(offset):
  ys=[]
  for x in xps:
   lo=(1002 if 295<x<667 else 1039)-offset
   hi=1088-offset
   y=np.arange(lo,hi)
   w=np.maximum(0,230-a[y,x].mean(axis=-1))
   ys.append(np.average(y,weights=w)if w.sum()>0 else np.nan)
  return np.array(ys)

 def smooth(y,sigma):
  k=np.arange(-int(4*sigma)-1,int(4*sigma)+2)
  w=np.exp(-k*k/(2*sigma*sigma))
  return np.convolve(y,w/w.sum(),'same')
 def cc(u,v):
  return np.corrcoef(u,v)[0,1]
 def check(B,A):
  use=np.isfinite(B) & (xps>=121)&(xps<1180)
  B=np.interp(xps,xps[use],B[use]);out=[]
  for sg in [.45,.65,.9,1.25]:
   a=smooth(A,sg)
   u=a-smooth(a,6);v=B-smooth(B,6)
   use2=use&(xps>=160)&(xps<1140)
   for d in range(-8,9):
    out.append((cc(np.roll(u,d)[use2],v[use2]),d,sg,cc(np.roll(a,d)[use2],B[use2])))
  raw0,tol,scale,full=max(out)
  a=smooth(A,.65)
  u=a-smooth(a,6);v=B-smooth(B,6)
  return cc(u[use2],v[use2]),raw0,tol,scale,full,u[use2],v[use2]
 offsets=(0,76,152,225,300,375)
 groups=['Dy55Co20Al25','B0.5','C0.5','N0.5','N0.2','Si0.5*']
 old=['Dy55Co20Al25','Si1','Si3']
 coefs=np.zeros((6,3))
 rows=[];traces={}
 for i,off in enumerate(offsets):
  b=getcurve(off)
  assert np.isfinite(b).all()
  for j,t in enumerate(sy):
   c,m,d,sg,cr,u,v=check(b,t)
   coefs[i,j]=c;traces[i,j]=(u,v)
   rows.append(dict(Shao2021=old[j],Luo2024_graph=groups[i],angle_start=round(20+(160-90)*60/1474,4),angle_end=round(20+(1139-90)*60/1474,4),pixels=980,fixed_r=round(float(c),6),max_r=round(float(m),6),shift_px=d,sigma_px=sg,full_r_at_max=round(float(cr),6)))
 return rows,coefs,traces,groups,old
rows,M,traces,groups,old=profiles()
with (D/'trace_check.csv').open('w',encoding='utf-8-sig',newline='')as f:
 w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
print('fixed matches', M[0,0],M[5,1],'maximum over other pairs',max(r['max_r']for n,r in enumerate(rows) if n not in(0,16)))
assert M[0,0]>.7 and M[5,1]>.7 and (M>.3).sum()==2
im=Image.new('RGB',(1500,900),'#f4f7f9')
draw=ImageDraw.Draw(im)
def label(x,y,t,size=22,c='#17354C',bold=False,a='la'):
 path=Path(os.environ['WINDIR'])/'Fonts'/('segoeuib.ttf'if bold else'segoeui.ttf')
 draw.text((x,y),t,font=ImageFont.truetype(str(path),size),fill=c,anchor=a)
label(54,30,'Совпадают ли детали рентгенограмм Dy–Co–Al?',39,bold=True)
label(56,92,'Shao и соавт., 2021, рис. 1а     /     Luo и соавт., 2024, рис. 1b',25)
draw.rounded_rectangle((40,166,684,738),20,fill='white')
draw.rounded_rectangle((705,166,1460,738),20,fill='white')
label(64,190,'Корреляция после вычитания фона',28,bold=True)
label(65,244,'Luo 2024',20,bold=True)
label(423,237,'Shao 2021',20,bold=True,a='ma')
for j,t in enumerate(['Без добавки','Si 1%','Si 3%']): label(287+139*j,279,t,19,a='ma')
for i,g in enumerate(['Без добавки','B 0,5%','C 0,5%','N 0,5%','N 0,2%','Si 0,5%*']):
 y=310+i*65;label(64,y+29,g,21,a='lm')
 for j in range(3):
  x=222+139*j;v=M[i,j]
  draw.rounded_rectangle((x,y,x+130,y+57),7,fill='#006E73'if v>.5 else'#E8EFF1')
  label(x+65,y+29,f'{0 if abs(v)<.005 else v:.2f}'.replace('.',','),23,'white'if v>.5 else'#17354C',True,a='mm')
label(732,190,'Фрагменты профилей без фона',28,bold=True)
for j,(txt,color)in enumerate([('Shao 2021','#007E82'),('Luo 2024','#CE6424')]):
 x=735+j*240;draw.line((x,260,x+48,260),fill=color,width=4);label(x+60,258,txt,21,a='lm')
for row,(i,j)in enumerate([(0,0),(5,1)]):
 y0=403+row*212
 label(734,y0-112,['Без добавки, 4 мм','С кремнием, 10 мм'][row],22,bold=True)
 xx=np.arange(160,1140);deg=20+(xx-90)*60/1474
 def X(t):return 750+(t-38)*139
 for y in [-2,0,2]:
  draw.line((750,y0-y*19,1410,y0-y*19),fill='#E0E6E9',width=1)
 for x in range(38,43):
  draw.line((X(x),y0-72,X(x),y0+72),fill='#E0E6E9')
  label(X(x),y0+76,str(x)+'°',17,a='ma')
 for k,z in enumerate(traces[i,j]):
  v=-(z-z.mean())/z.std()
  pts=[(X(t),y0-q*19)for t,q in zip(deg,v)if 38<=t<=42.75]
  draw.line(pts,fill=['#007E82','#CE6424'][k],width=3)
label(54,773,'* В подписи кривой Luo указано 0,5 ат.% Si. В тексте статьи указан 1 ат.% Si.',22,bold=True)
label(54,818,'Слева 980 отсчётов при 2θ от 22,85° до 62,70°. Справа фрагмент в единицах стандартного отклонения.',21)
label(54,855,'Совпадение деталей указывает на возможную повторную публикацию измерений. Исходных данных прибора нет.',21)
im.save(D/'trace_check.png')

